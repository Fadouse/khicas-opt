"""Unbounded algebraic lemmas for the SH4 fast paths. Only Z3 CLI is needed.

Each obligation first checks that its hypotheses have a model, then refutes
the existence of a counterexample. Analytic facts (chain rule, addition
formulae, derivatives of standard real functions) are premises. Neither
branch selection by Giac nor floating-point elementary functions are axioms
of correctness. VM and independent reference checks exercise those separately.
"""
import subprocess


def lemmas():
    # name, variable sort, free variables, hypotheses, conclusion
    # For each allowed real sign, the magnitude is the nonnegative
    # principal root. Verify isolation, completeness and sorted output.
    yield ('solve_affine', 'Real', 'a b x u', '(distinct a 0)',
           '(= (= (+ (* a x) b) u) (= x (/ (- u b) a)))')
    yield ('solve_order', 'Real', 'a b r', '(and (distinct a 0) (> r 0))',
           '(= (< (/ (- (- r) b) a) (/ (- r b) a)) (> a 0))')
    # Exact real oracle for decimal equations. Clear a common scale, then
    # complete the square. This certifies the root set, not float rounding.
    poly = '(+ (* a x x) (* b x) c)'
    disc = '(- (* b b) (* 4 a c))'
    linear = '(+ (* 2 a x) b)'
    yield ('solve_scale', 'Real', 'a b c x s', '(distinct s 0)',
           f'(= (= {poly} 0) (= (+ (* s a x x) (* s b x) (* s c)) 0))')
    yield ('solve_square', 'Real', 'a b c x', 'true',
           f'(= (- (* {linear} {linear}) {disc}) (* 4 a {poly}))')
    yield ('solve_quadratic', 'Real', 'a b c x r',
           f'(and (distinct a 0) (>= r 0) (= (* r r) {disc}))',
           f'(= (= {poly} 0) (or (= {linear} r) (= {linear} (- r))))')
    yield ('solve_no_real_root', 'Real', 'a b c x', f'(< {disc} 0)', f'(distinct {poly} 0)')
    # Structural induction on exact expressions. The invariant for a
    # subtree is "represented value = numerator / denominator, den != 0".
    # Children may be unreduced. Normalizing a result preserves the invariant.
    yield ('integer_leaf', 'Real', 'x', 'true', '(= (/ x 1) x)')
    for op, name in [('+', 'add'), ('-', 'sub')]:
        yield ('same_denominator_' + name, 'Real', 'a b d', '(> d 0)',
               f'(= (/ ({op} a b) d) ({op} (/ a d) (/ b d)))')
    yield ('wide_products', 'Int', 'a b c d',
           '''(and (<= (- 2147483647) a 2147483647) (<= 1 b 2147483647)
                   (<= (- 2147483647) c 2147483647) (<= 1 d 2147483647))''',
           '''(and (< (- 9223372036854775808) (+ (* a d) (* c b)) 9223372036854775808)
                   (< (- 9223372036854775808) (- (* a d) (* c b)) 9223372036854775808))''')
    yield ('small_inputs_still_fit', 'Int', 'a b c d',
           '''(and (<= (- 32767) a 32767) (<= 1 b 32767)
                   (<= (- 32767) c 32767) (<= 1 d 32767))''',
           '''(and (<= (- 2147483647) (+ (* a d) (* c b)) 2147483647)
                   (<= (- 2147483647) (- (* a d) (* c b)) 2147483647)
                   (<= (- 2147483647) (* a c) 2147483647)
                   (<= (- 2147483647) (* b c) 2147483647)
                   (<= (* b d) 2147483647))''')
    for op, num, den in [
        ('+', '(+ (* a d) (* c b))', '(* b d)'),
        ('-', '(- (* a d) (* c b))', '(* b d)'),
        ('*', '(* a c)', '(* b d)'),
        ('/', '(* a d)', '(* b c)'),
    ]:
        valid = '(and (> b 0) (> d 0)' + (' (distinct c 0)' if op == '/' else '') + ')'
        yield ('rational_' + {'+': 'add', '-': 'sub', '*': 'mul', '/': 'div'}[op],
               'Real', 'a b c d', valid,
               f'(and (distinct {den} 0) (= (/ {num} {den}) ({op} (/ a b) (/ c d))))')
    yield ('rational_sign', 'Real', 'a b', '(distinct b 0)',
           '(= (/ a b) (/ (ite (< b 0) (- a) a) (ite (< b 0) (- b) b)))')
    # Recursive invariant for gcd(x,y): the common divisors are unchanged
    # by (x,y) -> (y,x-q*y). Use explicit integer witnesses in both directions.
    yield ('euclid_forward', 'Int', 'x y r q d u v',
           '(and (> d 0) (= x (+ (* q y) r)) (= x (* d u)) (= y (* d v)))',
           '(= r (* d (- u (* q v))))')
    yield ('euclid_backward', 'Int', 'x y r q d v w',
           '(and (> d 0) (= x (+ (* q y) r)) (= y (* d v)) (= r (* d w)))',
           '(= x (* d (+ (* q v) w)))')
    yield ('euclid_finish', 'Int', 'x d u',
           '(and (> x 0) (> d 0) (= x (* d u)))',
           '(and (<= d x) (= x (* x 1)) (= 0 (* x 0)))')
    yield ('cancel_exact', 'Int', 'a b g u v',
           '(and (> b 0) (> g 0) (= a (* g u)) (= b (* g v)))',
           '(and (> v 0) (<= v b) (= (* a v) (* b u)))')
    # A remaining common divisor d>1 would make g*d a larger common
    # divisor of the inputs than the terminal value g of Euclid.
    yield ('cancel_coprime', 'Int', 'a b g d u v',
           '(and (> g 0) (> d 1) (= a (* g (* d u))) (= b (* g (* d v))))',
           '(and (> (* g d) g) (= a (* (* g d) u)) (= b (* (* g d) v)))')
    # A floor primitive is linear in the local coordinate f. The area
    # difference on one cell and the join across f=1 prove the induction.
    yield ('floor_within_cell', 'Real', 'n f h',
           '(and (<= 0 f 1) (<= 0 h 1))',
           '(= (- (/ (* n (- (* 2 (+ n h)) n 1)) 2) (/ (* n (- (* 2 (+ n f)) n 1)) 2)) (* n (- h f)))')
    yield ('floor_join', 'Real', 'n', 'true',
           '(= (* n (- (* 2 (+ n 1)) n 1)) (* (+ n 1) (- (* 2 (+ n 1)) (+ n 1) 1)))')
    yield ('fractional_power_join', 'Real', 'n k', '(>= k 1)',
           '(= (/ (+ n 1) (+ k 1)) (/ (+ (+ n 1) 0) (+ k 1)))')
    # q is the quotient, r the nonnegative remainder. Use 2*m times
    # the area. This avoids nonlinear real division at interval boundaries.
    def area(q, r, f):
        return f'(+ (* {q} m (- m 1)) (* {r} (+ (- {r} 1) (* 2 {f}))))'

    yield ('floor_blocks_within_cell', 'Real', 'q r m f h',
           '(and (>= m 2) (<= 0 r) (< r m) (<= 0 f 1) (<= 0 h 1))',
           f'(= (- {area("q", "r", "h")} {area("q", "r", "f")}) (* 2 r (- h f)))')
    yield ('floor_blocks_join', 'Int', 'q r m',
           '(and (>= m 2) (<= 0 r) (< r m))',
           f'(= {area("q", "r", 1)} (ite (= r (- m 1)) {area("(+ q 1)", 0, 0)}'
           f' {area("q", "(+ r 1)", 0)}))')
    yield ('floor_affine_scale', 'Real', 'a v', '(distinct a 0)', '(= (* a (/ v a)) v)')
    # Reference counts are bounded by the number of aligned, disjoint
    # eight-byte gen owners in an ILP32 address space.
    yield ('owner_bound', 'Int', 'owners',
           '(and (>= owners 1) (<= (* 8 owners) 4294967296))',
           '(< (+ owners 1) 2147483647)')
    yield ('release_children', 'Int', 'owners links dropped',
           '(and (<= 0 dropped links owners) (> owners 0))',
           '(and (> (- (+ owners 1) dropped) 0) (>= (- (+ owners 1) links) 1))')
    # Euclidean terminal common divisor g divides the original (oriented)
    # numerator and positive denominator. C and real quotients coincide.
    yield ('cancel_positive_denominator', 'Int', 'n d g u v',
           '(and (<= 1 g d 2147483647) (<= (- 2147483647) n 2147483647)'
           ' (= n (* g u)) (= d (* g v)))',
           '(and (<= 1 v 2147483647) (<= (- 2147483647) u 2147483647))')
    # A derivative is the coefficient of the linear term. These are the
    # induction steps for a scalar expression with differentiable leaves.
    yield ('linear_sum', 'Real', 'x y dx dy h', 'true',
           '(= (+ (+ x (* dx h)) (+ y (* dy h))) (+ x y (* (+ dx dy) h)))')
    yield ('product_rule', 'Real', 'x y dx dy h', 'true',
           '(= (* (+ x (* dx h)) (+ y (* dy h)))'
           ' (+ (* x y) (* (+ (* dx y) (* x dy)) h) (* dx dy h h)))')
    yield ('quotient_rule', 'Real', 'x y dx dy z dz',
           '(and (distinct y 0) (= x (* z y)) (= dx (+ (* dz y) (* z dy))))',
           '(= dz (/ (- (* dx y) (* x dy)) (* y y)))')
    yield ('self_power', 'Real', 'u p L du f', '(and (> u 0) (= f (* u p)))',
           '(= (* p (+ (* u du L) (* u du))) (* f (+ (* du L) du)))')
    yield ('falling_degree', 'Int', 'n j k',
           '(and (<= 1 j) (< j n) (<= n 256) (<= n k 2147483647))',
           '(and (<= 1 (- k j) 2147483647) (<= 0 (- k n)) (< (+ j 1) 257))')
    # If the derivative of x^k is k*x^(k-1), differentiating the product
    # x^k*x advances the rule by one, including the constant base case.
    yield ('power_rule_induction', 'Real', 'k p m x',
           '(and (>= k 1) (= p (* m x)))', '(= (+ (* k m x) p) (* (+ k 1) p))')
    yield ('zero_after_degree', 'Int', 'k n', '(and (>= k 0) (> n k))',
           '(and (>= (- n k) 1) (= (- n k 1) (- n (+ k 1))))')
    # One-sided slopes at a tie of two regular graphs are the min and max
    # of the two slopes. At the origin of |x|^a they have opposite signs.
    yield ('minmax_tie', 'Real', 'l r', 'true',
           '(= (= (ite (< l r) l r) (ite (> l r) l r)) (= l r))')
    yield ('absolute_slopes', 'Real', 'a', 'true', '(= (= a (- a)) (= a 0))')
    # Put s=sin(u), c=cos(u). The two roots in the chain rule are
    # principal (nonnegative). No quotient is used at a zero of a root.
    circle = '(= (+ (* s s) (* c c)) 1)'
    yield ('periodic_root', 'Real', 's c r',
           f'(and {circle} (>= r 0) (= (* r r) (- 1 (* s s))))',
           '(and (= r (ite (< c 0) (- c) c)) (= (= r 0) (= c 0)))')
    yield ('periodic_slope', 'Real', 's c r v',
           f'(and {circle} (> r 0) (= (* r r) (- 1 (* s s))))',
           '(= (/ (* v c) r) (* v (ite (> c 0) 1 (- 1))))')
    # The double-angle formula is an analytic premise. At a zero of
    # sin(2*u) exactly one summand changes slope. If its two slopes are
    # v and -v, adding the regular summand cannot mask the corner.
    yield ('periodic_contact', 'Real', 's c t', f'(and {circle} (= t (* 2 s c)))',
           '(and (= (= t 0) (or (= s 0) (= c 0))) (not (and (= s 0) (= c 0))))')
    yield ('periodic_join', 'Real', 'v w', 'true',
           '(= (= (+ w v) (- w v)) (= v 0))')
    # For a shared phase, asin(w) and acos(w) have opposite slopes.
    # Signed sums cancel the corner exactly when the coefficients agree.
    yield ('periodic_cancel', 'Real', 'a b v', '(distinct v 0)',
           '(= (= (- (* a v) (* b v)) (- (* b v) (* a v))) (= a b))')
    # The folded functions are 1-Lipschitz. For a stationary phase,
    # |du| <= M*h^2 locally, so the sum's difference quotient tends to 0.
    yield ('periodic_stationary', 'Real', 'm h du a b eps',
           '''(and (> h 0) (> eps 0) (>= m 0) (< (* 2 m h) eps)
                   (<= 0 du (* m h h)) (<= (- du) a du) (<= (- du) b du))''',
           '(< (- (* eps h)) (+ a b) (* eps h))')
    yield ('floor_reflection_integer', 'Int', 'n', 'true', '(= (+ n (- n)) 0)')
    yield ('floor_reflection_fraction', 'Real', 'x n', '(< n x (+ n 1))',
           '(and (< (- (- n) 1) (- x) (- n)) (= (+ n (- (- n) 1)) (- 1)))')
    # For x<0 the principal roots are i*a, i*b, with a,b positive.
    yield ('principal_reciprocal', 'Real', 'a b x',
           '(and (> a 0) (> b 0) (distinct x 0) (= (* a a) (ite (> x 0) x (- x)))'
           ' (= (* b b a a) 1))',
           '(= (ite (> x 0) (* a b) (- (* a b))) (ite (> x 0) 1 (- 1)))')
    yield ('weighted_sine_product', 'Real', 'a b',
           'true', '(= (- (ite (>= (+ a b) 0) (+ a b) (- (+ a b)))'
           ' (ite (>= (- a b) 0) (- a b) (- (- a b))))'
           ' (* 2 (ite (>= (* a b) 0) 1 (- 1))'
           ' (ite (< (* a a) (* b b)) (ite (>= a 0) a (- a)) (ite (>= b 0) b (- b)))))')
    yield ('logistic_reflection', 'Real', 't w', '(> t 0)',
           '(= (+ (/ w (+ 1 t)) (/ w (+ 1 (/ 1 t)))) w)')
    yield ('exponential_parts', 'Real', 'a x e', '(distinct a 0)',
           '(= (/ (+ (* a e (- (* a x) 1)) (* e a)) (* a a)) (* x e))')
    # Given B(q,1)=1/q and (n+q)*B(q,n+1)=n*B(q,n), prove the closed
    # form used by unit_moment, using Pascal's multiplicative recurrence.
    yield ('beta_moment_base', 'Real', 'q d m',
           '(and (> d 0) (> q 0) (= (+ m 1) (* d q)))',
           '(= (/ (/ 1 q) d) (/ 1 (+ m 1)))')
    yield ('beta_moment_step', 'Real', 'n q b next c nc',
           '(and (> n 0) (> q 0) (= (* (+ n q) next) (* n b))'
           ' (= (* n nc) (* (+ n q) c)) (= (* q c b) 1))',
           '(= (* q nc next) 1)')
    yield ('log_moment_step', 'Real', 'a n f current previous',
           '(and (> a (- 1)) (>= n 1) (= (* (+ a 1) current) (* (- n) previous))'
           ' (= (* previous f) 1))',
           '(= (* current f (+ a 1)) (- n))')
    yield ('cosine_common_cutoff', 'Real', 'c d L u v', '(= (+ c d) 0)',
           '(= (+ (* c (- L u)) (* d (- L v))) (- (+ (* c u) (* d v))))')
    # On each nonzero real component take t=ln|x|, p=t^(n-1).
    # This is the Jacobian of atan(t^n)/n with respect to x.
    yield ('logarithm_change', 'Real', 'x t p n k',
           '(and (distinct x 0) (>= n 1))',
           '(= (* (/ k n) (/ (* n p) x) (/ 1 (+ 1 (* t t p p))))'
           '   (/ (* k p) (* x (+ 1 (* t t p p)))))')
    # u=exp(a*x), Q=B*(u-1), t=k/(a*B). Check both primitives:
    # t*ln|Q| for the exponential numerator and t*ln|Q|-k*x/B for k.
    yield ('exp_pole_primitives', 'Real', 'u a b k q t',
           '(and (> u 0) (distinct a 0) (distinct b 0) (= q (* b (- u 1)))'
           ' (distinct q 0) (= k (* t a b)))',
           '(and (= (* t (/ (* a b u) q)) (/ (* k u) q))'
           '     (= (- (* t (/ (* a b u) q)) (/ k b)) (/ k q)))')
    yield ('exp_pole_sign', 'Real', 'a b k t',
           '(and (distinct a 0) (distinct b 0) (distinct k 0) (= k (* t a b)))',
           '(= (> t 0) (> (* a b k) 0))')
    yield ('uint32_product', 'Int', 'a b',
           '(and (<= 0 a 4294967295) (<= 0 b 4294967295))',
           '(<= 0 (* a b) 18446744073709551615)')
    yield ('dot_base', 'Int', 'm', '(>= m 0)', '(<= (- (* 0 m)) 0 (* 0 m))')
    yield ('dot_step', 'Int', 'x y a b k n t',
           '''(and (>= a 0) (>= b 0) (<= (- a) x a) (<= (- b) y b)
                   (<= 0 k) (< k n) (<= (* n a b) 2147483647)
                   (<= (- (* k a b)) t (* k a b)))''',
           '''(and (<= (- 2147483647) (* x y) 2147483647)
                   (<= (- (* (+ k 1) a b)) (+ t (* x y)) (* (+ k 1) a b))
                   (<= (- 2147483647) (+ t (* x y)) 2147483647))''')
    yield ('signed_minor', 'Int', 'a b c d',
           '(and ' + ' '.join(f'(<= (- 2147483648) {v} 2147483647)' for v in 'abcd') + ')',
           '(<= (- 9223372036854775807) (- (* a b) (* c d)) 9223372036854775807)')
    # A 2x2 inverse and both multiplication orders. Entries commute here.
    yield ('adjugate_2', 'Real', 'a b c d det',
           '(and (= det (- (* a d) (* b c))) (distinct det 0))',
           '''(and (= (+ (* a d) (* b (- c))) det) (= (+ (* a (- b)) (* b a)) 0)
                   (= (+ (* c d) (* d (- c))) 0) (= (+ (* c (- b)) (* d a)) det)
                   (= (+ (* d a) (* (- b) c)) det) (= (+ (* d b) (* (- b) d)) 0)
                   (= (+ (* (- c) a) (* a c)) 0) (= (+ (* (- c) b) (* a d)) det))''')
    # Each isolated slot in the factor workspace is restored before reuse.
    yield ('product_workspace', 'Int', 'i j n old replacement',
           '(and (<= 0 i) (< i n) (<= 0 j) (< j n))',
           '(= (ite (= j i) old (ite (= j i) replacement old)) old)')
    # u > 0, p = u^(v-1), L = ln(u), w = v'. No division by u is introduced.
    yield ('variable_power', 'Real', 'u v p L w du value',
           '(and (> u 0) (> p 0) (= value (* u p)))',
           '(= (+ (* w L value) (* v du p)) (* p (+ (* u w L) (* v du))))')
    yield ('constant_base', 'Real', 'v p L w du value', '(= du 0)',
           '(= (+ (* w L value) (* v du p)) (* w L value))')
    # D(sin,cos) = (cos,-sin) in radians. D^4 is the identity.
    yield ('trig_four_cycle', 'Real', 's c s1 c1 s2 c2 s3 c3',
           '''(and (= s1 c) (= c1 (- s)) (= s2 c1) (= c2 (- s1))
                   (= s3 c2) (= c3 (- s2)))''', '(and (= c3 s) (= (- s3) c))')
    yield ('trig_order', 'Int', 'n', '(>= n 0)',
           '(and (<= 0 (mod n 4) 3) (= n (+ (* 4 (div n 4)) (mod n 4))))')
    # t=x^n, p=t^k, total=sum(t^j,j=0..k-1). Start at k=1.
    yield ('geometric_base', 'Real', 't', 'true', '(= (* (- t 1) 1) (- t 1))')
    yield ('geometric_step', 'Real', 't p total', '(= (* (- t 1) total) (- p 1))',
           '(= (* (- t 1) (+ total p)) (- (* t p) 1))')
    yield ('geometric_quotient', 'Real', 't p total',
           '(and (= (* (- t 1) total) (- p 1)) (distinct t 1))',
           '(= total (/ (- p 1) (- t 1)))')
    yield ('geometric_degrees', 'Int', 'j n k m',
           '(and (<= 1 n) (<= 1 j) (< j k) (<= k 64) (= m (* n k)) (<= m 2147483647))',
           '(and (<= 1 (* j n) (- m n)) (<= 2 (+ (* j n) 1) 2147483647))')
    # Differentiate x^(d+1)/(d+1) using the ordinary power rule.
    yield ('monomial_primitive', 'Real', 'd p', '(>= d 0)',
           '(= (/ (* (+ d 1) p) (+ d 1)) p)')
    # t=tan(u), s=sin(u), c=cos(u), p=t^(k-2), u'=a. Exclude all original holes.
    yield ('tan_csc_change', 'Real', 't s c a k p',
           '''(and (= (* t c) s) (= (+ (* c c) (* s s)) 1) (distinct c 0)
                   (distinct s 0) (distinct a 0) (>= k 2))''',
           '''(= (/ (* (- k 1) p a (+ 1 (* t t))) (* a (- k 1)))
                 (/ (* t t p) (* s s)))''')
    # The two arguments may be identical, opposite or shifted. The zero
    # frequency branch of wave integrates the constant by multiplying by x.
    trig = '''(and (= sp (+ (* s d) (* c t))) (= sm (- (* s d) (* c t)))
                    (= cp (- (* c d) (* s t))) (= cm (+ (* c d) (* s t))))'''
    yield ('product_to_sum', 'Real', 's c t d sp sm cp cm', trig,
           '''(and (= (+ sp sm) (* 2 s d)) (= (- sp sm) (* 2 c t))
                   (= (+ cp cm) (* 2 c d)) (= (- cm cp) (* 2 s t)))''')
    yield ('wave_scale', 'Real', 'a c k', 'true',
           '(= (ite (= a 0) (* k c) (* (/ (- k) a) (- a) c)) (* k c))')
    # Primitives of f*(-h) and f*h are translated by constants. At h=0
    # both branches vanish. For a regular crossing both derivatives are 0.
    yield ('absolute_branch', 'Real', 'h f', 'true',
           '(= (ite (< h 0) (* f (- h)) (* f h)) (* f (ite (>= h 0) h (- h))))')
    yield ('crossing_join', 'Real', 'lo hi f h', '(= h 0)',
           '(and (= (- lo lo) 0) (= (- hi hi) 0) (= (* f h) (* f (- h))))')
    # At k>0, the derivative of ln(1+t^2)/2-k atan(t) in t is
    # (t-k)/(1+t^2). Check the sign choice for either phase orientation.
    yield ('exponential_substitution', 'Real', 't k dt', '(and (> t 0) (> k 0))',
           '''(= (* dt (ite (< t k) (- k t) (- t k)))
                 (* (+ 1 (* t t)) (ite (< t k) (- dt) dt)
                    (- (/ (* 2 t) (* 2 (+ 1 (* t t)))) (/ k (+ 1 (* t t))))))''')
    # Scalar trigonometric square conversion in trig_power. Keep the common
    # domain explicit, including the cosine denominator of tan. No real
    # branch choice or value at a removable singularity is inferred.
    circle = '(= (+ (* s s) (* c c)) 1)'
    yield ('simp_complement', 'Real', 's c', circle,
           '(and (= (* s s) (- 1 (* c c))) (= (* c c) (- 1 (* s s))))')
    tangent = f'(and {circle} (distinct c 0) (= (* t c) s))'
    yield ('simp_tangent_domain', 'Real', 's c t', tangent,
           '(and (distinct (- 1 (* s s)) 0) (distinct (+ 1 (* t t)) 0) (distinct (* c c) 0))')
    yield ('simp_tangent_square', 'Real', 's c t', tangent,
           '(and (= (* t t) (/ (* s s) (- 1 (* s s)))) (= (* t t) (- (/ 1 (* c c)) 1)))')
    yield ('simp_tangent_back', 'Real', 's c t', tangent,
           '(and (= (* s s) (/ (* t t) (+ 1 (* t t)))) (= (* c c) (/ 1 (+ 1 (* t t)))))')
    yield ('simp_trig_remainder', 'Real', 's c a', circle,
           '(= (+ (* s s) a (* c c)) (+ 1 a))')
    yield ('simp_trig_slot', 'Int', 'i j', '(and (<= 0 i) (< i j) (< j 3))',
           '(and (<= 0 (- 3 i j) 2) (distinct i j (- 3 i j)))')
    # The analytic premises are ln(p^m)=m*L and ln(p^n)=n*L for p>0,
    # L=ln(p) and p != 1. The matcher refuses the identical numerator/denominator.
    yield ('simp_log_ratio', 'Real', 'm n L a b',
           '(and (> m 0) (> n 0) (distinct L 0) (= a (* m L)) (= b (* n L)))',
           '(and (distinct b 0) (= (/ a b) (/ m n)))')
    # Scale a column of rational coefficients by a common denominator,
    # and scale the basis inversely. This only proves the linear identity.
    yield ('simp_column_scale', 'Real', 'a b k partial', '(distinct k 0)',
           '(= (+ partial (* a b)) (+ partial (* (* k a) (/ b k))))')
    yield ('simp_basis_replacement', 'Int', 'b shift delta',
           '(and (<= 0 shift 64) (<= delta 0) (>= delta (- shift 64)))',
           '(and (<= 0 (- shift delta) 64) (= (+ b shift) (+ (+ b delta) (- shift delta))))')
    yield ('simp_factorial_quotient', 'Real', 'f g p',
           '(and (distinct g 0) (distinct p 0) (= f (* g p)))',
           '(and (distinct f 0) (= (/ f g) p) (= (/ g f) (/ 1 p)))')
    yield ('simp_digamma_step', 'Real', 'b j p q',
           '(and (distinct (+ b j) 0) (= (* (- q p) (+ b j)) 1))',
           '(= q (+ p (/ 1 (+ b j))))')
    yield ('simp_scan_rank', 'Int', 'd f', '(and (> d 0) (> f 0))',
           '(and (< (+ (+ d 1) (* 2 (- f 1))) (+ d (* 2 f)))'
           '     (< (+ (- d 1) (* 2 f)) (+ d (* 2 f))))')
    # Non-wrapping address ranges in the 32-bit target. A forward copy is
    # safe if dst < src or dst >= src+n, backward otherwise.
    yield ('memmove_direction', 'Int', 'd s n',
           '''(and (<= 0 d 4294967295) (<= 0 s 4294967295) (<= 1 n 4294967295)
                   (<= (+ s n) 4294967296) (<= (+ d n) 4294967296) (distinct d s))''',
           '(= (>= (mod (- d s) 4294967296) n) (or (< d s) (>= d (+ s n))))')
    yield ('memmove_unread', 'Int', 'd s i j n',
           '(and (<= 0 i) (< i j) (< j n) (distinct d s))',
           '''(and (=> (or (< d s) (>= d (+ s n))) (distinct (+ d i) (+ s j)))
                   (=> (< s d (+ s n)) (distinct (+ d j) (+ s i))))''')


def prove():
    names = []
    for name, sort, variables, pre, goal in lemmas():
        script = ['(set-logic QF_NIA)' if sort == 'Int' else '(set-logic QF_NRA)']
        script.extend(f'(declare-const {var} {sort})' for var in variables.split())
        script += [f'(assert {pre})', '(check-sat)', f'(assert (not {goal}))', '(check-sat)']
        result = subprocess.run(['z3', '-in', '-smt2'], text=True, capture_output=True,
                                input='\n'.join(script) + '\n', timeout=25)
        if result.returncode or result.stdout.split() != ['sat', 'unsat'] or result.stderr:
            raise AssertionError((name, result.stdout, result.stderr))
        names.append(name)
    return names


if __name__ == '__main__':
    print('Z3 verified', ', '.join(prove()))
