"""A-level integration checks. Form checks and numerical checks are independent."""
import math
from math import asin, atan, sin, cos, cosh, sinh, tan, tanh, exp, log, sqrt

from run import run


R = '((4*sinh(x)-2)/cosh(x))'
AREA = f'({R}^2-cosh(x)^2)/2'
LOW = 'ln(1+sqrt(2))'
HIGH = 'ln(3+sqrt(10))'
PRIMITIVE = '31*x/4-6*tanh(x)+8*sech(x)-sinh(x)*cosh(x)/4'
VALUE = '31/4*ln((3+sqrt(10))/(1+sqrt(2)))-7*sqrt(10)/4-3*sqrt(2)/4'
INTEGRAL = f'int({AREA},x,asinh(1),asinh(3))'

SECTOR_STEPS = [
    f'integrate(8-6*sech(x)^2-8*tanh(x)*sech(x),x,{LOW},{HIGH})-'
    f'integrate((cosh(2*x)+1)/4,x,{LOW},{HIGH})',
    '(8*x-6*tanh(x)+8*sech(x))-(x/4+sinh(2*x)/8)',
    PRIMITIVE,
    f'(31*{HIGH}/4-7*sqrt(10)/4)-(31*{LOW}/4+3*sqrt(2)/4)',
    VALUE,
]

FORMS = [
    ('int(2*asinh(2*x+1),x,-2,1)', '0'),
    ('int(2*asinh(2*x+1),x)', '(2*x+1)*asinh(2*x+1)-sqrt(1+(2*x+1)^2)'),
    ('intsteps(sqrt(x)*sqrt(1-4/x+4/x^2),x,1,3)[0]',
     'integrate(-sqrt(x)+2/sqrt(x),x,1,2)+integrate(sqrt(x)-2/sqrt(x),x,2,3)'),
    ('intsteps(sqrt(x)*sqrt(1-4/x+4/x^2),x,1,3)[2]', '16*sqrt(2)/3-2*sqrt(3)-10/3'),
    ('intsteps((1+x)^n*sin(pi*x),x,0,1)[2]',
     'pi^2*integrate((1+x)^n*sin(pi*x),x,0,1)=(pi*(2^n+1)-n*(n-1)*integrate((1+x)^(n-2)*sin(pi*x),x,0,1))'),
    # Cambridge 9231/01 June 2007, surface of revolution, polar area,
    # and the first two members of a reduction formula.
    ('int(8*pi*sqrt(t)*sqrt((1-1/t)^2+4/t),t,1,4)', '160/3*pi'),
    ('intsteps(exp(x)^2/2,x,0,pi/2)', 'list[integrate(exp(2*x)/2,x,0,pi/2),exp(2*x)/4,(exp(pi)-1)/4]'),
    ('int(1/(4-x^2),x,0,1)', 'ln(3)/4'),
    ('int(1/(4-x^2)^2,x,0,1)', '(3*ln(3)+4)/96'),
    ('int(exp(3*x)^2,x)', 'exp(6*x)/6'),
    ('int(exp(x)^3,x)', 'exp(3*x)/3'),
    (f'int({R},x)', '4*ln(cosh(x))-2*atan(sinh(x))'),
    (f'int({R}^2/2,x)', '8*x-6*tanh(x)+8*sech(x)'),
    (f'int({AREA},x)', PRIMITIVE),
    (f'simplify(int({AREA},x))', PRIMITIVE),
    (INTEGRAL, VALUE),
    (f'integrate({AREA},x,{LOW},{HIGH})', VALUE),
    (f'simplify({INTEGRAL})', VALUE),
    (f'simplify(subst({PRIMITIVE},x={HIGH})-subst({PRIMITIVE},x={LOW}))', VALUE),
    (f'simplify((integrate({R}^2,x,{LOW},{HIGH})-integrate(cosh(x)^2,x,{LOW},{HIGH}))/2)', VALUE),
    (f'simplify({INTEGRAL}-({VALUE}))', '0'),
    (f'simplify(diff(int({AREA},x),x)-({AREA}))', '0'),
    (f'simplify(diff(int({R},x),x)-{R})', '0'),
    ('simplify(cosh(x)^2-sinh(x)^2)', '1'),
    ('simplify(tanh(x)^2+sech(x)^2)', '1'),
    ('cosh(asinh(3))', 'sqrt(10)'),
    ('sinh(ln(sqrt(10)+3))', '3'),
    ('cosh(ln(2+sqrt(3)))', '2'),
    ('simplify(ln(3+sqrt(10))-ln(1+sqrt(2)))', 'ln((3+sqrt(10))/(1+sqrt(2)))'),
    ('int((1+2*sin(x))^2,x)', '3*x-sin(2*x)-4*cos(x)'),
    ('int(ln(x)^2,x)', 'x*ln(x)^2-2*x*ln(x)+2*x'),
    ('int(x*ln(x),x)', 'x^2*ln(x)/2-x^2/4'),
    ('int(x*sin(2*x),x)', '-x*cos(2*x)/2+sin(2*x)/4'),
    ('int(exp(2*x)*sin(3*x),x)', 'exp(2*x)*(2*sin(3*x)-3*cos(3*x))/13'),
    ('int(cos(2*t)^2,t)', 't/2+sin(4*t)/8'),
    ('int(sec(x)^2,x)', 'tan(x)'),
    ('int(cosec(x)^2,x)', '-cot(x)'),
    ('int(sec(x),x)', 'ln(abs(sec(x)+tan(x)))'),
    ('int(tan(x),x)', '-ln(abs(cos(x)))'),
    ('int(sech(x)^2,x)', 'tanh(x)'),
    ('int(cosech(x)^2,x)', '-coth(x)'),
    ('int(sinh(x)^3,x)', 'cosh(x)^3/3-cosh(x)'),
    ('int(1/sqrt(4-x^2),x)', 'asin(x/2)'),
    ('int(1/sqrt(x^2+4*x+9),x)', 'asinh((x+2)/sqrt(5))'),
    ('int(1/sqrt(x^2-4),x)', 'ln(abs(x+sqrt(x^2-4)))'),
    ('int(1/(4+(2*x-1)^2),x)', 'atan((2*x-1)/2)/4'),
    ('int(1/x,x,-1,1)', 'undef'),
    ('int(tan(x),x,0,pi)', 'undef'),
    ('int(tan(x),x,-pi,pi)', 'undef'),
    ('int(tan(x),x,-2,2)', 'undef'),
    ('int(tan(x),x,0,pi/2)', '+infinity'),
    ('int(tan(x),x,-pi/2,0)', '-infinity'),
    ('int(tan(x),x,-pi/2,pi/2)', 'undef'),
    ('int(1/cos(x),x,0,pi)', 'undef'),
    ('int(1/sin(x),x,-pi/4,pi/4)', 'undef'),
    ('int(sin(x)/cos(x),x,0,pi)', 'undef'),
    ('int(tan(2*x),x,0,pi/2)', 'undef'),
    ('int(tan(2*x+1),x,-2,2)', 'undef'),
    ('int(tan(x)^2,x,0,pi)', '+infinity'),
    ('int(1/sin(x)^2,x,-pi/2,pi/2)', '+infinity'),
    ('int(sec(x),x,0,pi/3)', 'ln(2+sqrt(3))'),
    ('int(csc(x),x,pi/6,pi/2)', 'ln(2+sqrt(3))'),
    ('int(tan(x),x,0,pi/4)', 'ln(2)/2'),
    ('int(tan(x),x,pi/4,0)', '-ln(2)/2'),
    ('int(tan(x),x,-pi/4,pi/4)', '0'),
    ('int(tan(2*x),x,0,pi/8)', 'ln(2)/4'),
    ('int(sin(2*x)^2,x,0,pi)', 'pi/2'),
    ('int(1/cos(2*x)^2,x,0,pi/8)', '1/2'),
    ('int(1/sqrt(4-x^2),x,-2,2)', 'pi'),
    ('int(x*asin(2*x),x)', 'x^2*asin(2*x)/2+x*sqrt(1-4*x^2)/8-asin(2*x)/16'),
    ('simplify(ln(2-sqrt(3)))', '-ln(2+sqrt(3))'),
    ('simplify(ln(sqrt(2)-1))', '-ln(1+sqrt(2))'),
    ('simplify(ln(sqrt(2)/2))', '-ln(2)/2'),
    ('simplify(ln(sqrt(10)-3))', '-ln(3+sqrt(10))'),
    ('intsteps(tan(x),x,0,pi)',
     'list[limit(integrate(tan(x),x,0,h),h,pi/2,-1)+limit(integrate(tan(x),x,h,pi),h,pi/2,1),-ln(abs(cos(x))),undef]'),
    ('intsteps(1/cos(x)^2,x,pi,0)[0]',
     'limit(integrate(1/cos(x)^2,x,pi,h),h,pi/2,1)+limit(integrate(1/cos(x)^2,x,h,0),h,pi/2,-1)'),
    ('intsteps(-csc(2*x)^2,x,0,pi/2)[0]',
     'limit(integrate(-(1/sin(2*x))^2,x,h,pi/4),h,0,1)+limit(integrate(-(1/sin(2*x))^2,x,pi/4,h),h,pi/2,-1)'),
    ('intsteps(tan(x),x,0,2*pi)[0]', 'cos(x)=0'),
    ('intsteps(-2*cot(-2*x)^3,x,5*pi/4,3*pi/4)[2]', 'undef'),
    ('intsteps(-2*csc(-2*x)^3,x,pi/4,0)[2]', '-infinity'),
    ('int(4*sec(2*x),x,0,pi/6)', 'ln(7+4*sqrt(3))'),
    ('int((tan(x)+2*sin(x))^2,x,0,pi/6)', '(pi-sqrt(3)+12*ln(3)-12)/6'),
    ('int((1+tan(x))*sec(x)^4,x,0,pi/6)', '(40*sqrt(3)+21)/108'),
    ('int(9*csc(x/2)^4/8,x,pi/3,4*pi/3)', '16*sqrt(3)/3'),
    ('int(2*sin(x/2)^2*(2*sin(x/2)),x,pi/3,pi/2)', '(-10*sqrt(2)+9*sqrt(3))/3'),
    ('intsteps(sin(x)*cos(2*x),x)', 'list[integrate((sin(3*x)-sin(x))/2,x),-cos(3*x)/6+cos(x)/2]'),
    ('intsteps(cos(x)*sin(3*x),x)', 'list[integrate((sin(4*x)+sin(2*x))/2,x),-cos(4*x)/8-cos(2*x)/4]'),
    ('intsteps(x*sqrt(2*x+5),x)',
     'list[u=(2*x+5),diff(2*x+5,x)=2,integrate(u^(3/2)/4-5*sqrt(u)/4,u),(2*x+5)^(5/2)/10-5*(2*x+5)^(3/2)/6]'),
    ('intsteps((x*cos(2*x))^2,x)',
     'list[integrate(x^2*(1+cos(4*x))/2,x),x^2*sin(4*x)/8+x*cos(4*x)/16-sin(4*x)/64+x^3/6]'),
    ('intsteps(1/(x*(x+1)),x,1,3)', 'list[integrate(1/x-1/(x+1),x,1,3),ln(abs(x))-ln(abs(x+1)),ln(3/2)]'),
    ('intsteps(exp(2*x)*sin(3*x),x)',
     'list[exp(2*x)/2*sin(3*x)-integrate(3*cos(3*x)*exp(2*x)/2,x),exp(2*x)*(2*sin(3*x)-3*cos(3*x))/13]'),
    ('int(1/(x-1),x,0,2)', 'undef'),
    ('int(1/(x-1)^2,x,0,2)', '+infinity'),
    ('int(x^3,x,-1,1)', '0'),
    ('int(1/sqrt(x),x,0,1)', '2'),
    ('int(x^(-2),x,1,+infinity)', '1'),
    ('int(ln(x),x,0,1)', '-1'),
    ('int(sqrt(4-x^2),x,0,2)', 'pi'),
    ('int(1/sqrt(1-4*x^2),x,0,1/2)', 'pi/4'),
    ('int(1/(x*(x+1)),x,1,3)', 'ln(3/2)'),
    ('int(x/(x^2+2),x,0,2)', 'ln(3)/2'),
    ('int(x*sec(x)^2,x)', 'x*tan(x)+ln(abs(cos(x)))'),
    ('int(sqrt(x)*ln(x),x)', '2*x^(3/2)*ln(x)/3-4*x^(3/2)/9'),
    ('int(x*atan(2*x),x)', 'x^2*atan(2*x)/2-x/4+atan(2*x)/8'),
    ('int((x*cos(2*x))^2,x)', 'x^2*sin(4*x)/8+x*cos(4*x)/16-sin(4*x)/64+x^3/6'),
    ('int((x*exp(-3*x/2))^2,x)', '(-9*x^2-6*x-2)/27*exp(-3*x)'),
    ('simplify(int(sec(x),x))', 'ln(abs(sec(x)+tan(x)))'),
    ('simplify(int(1/sqrt(x^2+4),x))', 'asinh(x/2)'),
    ('intsteps(x*sec(x)^2,x)', 'list[x*tan(x)-integrate(tan(x),x),x*tan(x)+ln(abs(cos(x)))]'),
    ('intsteps(sin(x)^2,x)', 'list[integrate(1/2-cos(2*x)/2,x),x/2-sin(2*x)/4]'),
    ('intsteps(x*ln(x),x)', 'list[x^2/2*ln(x)-integrate(x/2,x),x^2*ln(x)/2-x^2/4]'),
    ('intsteps(1/x,x,-1,1)', 'list[limit(integrate(1/x,x,-1,h),h,0,-1)+limit(integrate(1/x,x,h,1),h,0,1),ln(abs(x)),undef]'),
    (f'intsteps({AREA},x,asinh(1),asinh(3))',
     f'list[{",".join(SECTOR_STEPS)}]'),
    ('intsteps(x^(-3/4),x,0,4)',
     'list[limit(integrate(x^(-3/4),x,h,4),h,0,1),4*x^(1/4),4*sqrt(2)]'),
    ('int(1/x^2,x,-3,5)', '+infinity'),
    ('int(1/x^2,x,5,-3)', '-infinity'),
    ('int(1/x^3,x,-2,2)', 'undef'),
    ('int(1/x^3,x,-2,0)', '-infinity'),
    ('int(1/surd(x,3),x,-8,1)', '-9/2'),
    ('int(sqrt(x^4+2*x^3+x^2),x,-1,0)', '1/6'),
    ('intsteps(sqrt((x^2-x)^2+(2*x^(3/2))^2),x,0,sqrt(2))',
     'list[integrate(x^2+x,x,0,sqrt(2)),x^3/3+x^2/2,2*sqrt(2)/3+1]'),
    ('intsteps(x/(1-x^2)^(3/2),x,0,1/2)',
     'list[x=(sin(u)),diff(sin(u),u)=(cos(u)),integrate(sec(u)*tan(u),u,0,pi/6),1/sqrt(1-x^2),2/sqrt(3)-1]'),
    ('intsteps([x,2*x+1],x,0,1)', 'list[[integrate(x,x,0,1),integrate(2*x+1,x,0,1)],[x^2/2,x^2+x],[1/2,2]]'),
    ('intsteps([x,2*x])', 'list[[integrate(x,x),integrate(2*x,x)],[x^2/2,x^2]]'),
    ('intsteps(x*exp(x),x,0,1)',
     'list[(subst(x*exp(x),x,1))-(subst(x*exp(x),x,0))-integrate(exp(x),x,0,1),(x-1)*exp(x),1]'),
    ('intsteps(x^2,x,2,0)', 'list[integrate(x^2,x,2,0),x^3/3,-8/3]'),
    ('intsteps(1/(x-1),x,0,2)', 'list[integrate(1/(x-1),x,0,2),ln(abs(x-1)),undef]'),
    ('intsteps(x^2,t)[1]', 'x^2*t'),
    ('intsteps((2*x+3)/(x+1),x)', 'list[integrate(2+1/(x+1),x),2*x+ln(abs(x+1))]'),
    ('int(2*x/(x^2+9)-6/(3*x+2),x,0,+infinity)', 'ln(4/81)'),
    ('int((1+2*x)/(x+x^2)-sin(2*x)/(1-cos(2*x)),x,0,pi/4)', 'ln(sqrt(2)*pi*(4+pi)/16)'),
    ('int((2+2*cot(x/2))*csc(x/2)^4,x,pi/3,2*pi/3)', '(176*sqrt(3)+384)/27'),
    ('intsteps(2/(sqrt(2*x+3)+sqrt(2*x-1)),x,1,4)',
     'list[integrate((sqrt(2*x+3)-sqrt(2*x-1))/2,x,1,4),((2*x+3)^(3/2)-(2*x-1)^(3/2))/6,(-5*sqrt(5)+11*sqrt(11)-7*sqrt(7)+1)/6]'),
    ('intsteps((x+2)/(4*x^2+12*x+10),x,0,2)[2]', 'atan(7)/4-atan(3)/4+ln(5)/8'),
    ('x:=5', '5'),
    ('int(x^2,x)', 'x^3/3'),
    ('int(x^2,x,0,1)', '1/3'),
    ('int(x^2,x,0,x)', '125/3'),
    ('intsteps(x^2,x,0,1)', 'list[integrate(x^2,x,0,1),x^3/3,1/3]'),
    ('intsteps(x^2)', 'list[integrate(x^2,x),x^3/3]'),
    ('intsteps(x*ln(x))', 'list[x^2/2*ln(x)-integrate(x/2,x),x^2*ln(x)/2-x^2/4]'),
    ('x', '5'), ('purge(x)', '5'),
    ('u:=3', '3'),
    ('intsteps(1/(exp(u)+1),u)',
     'list[t=(exp(u)+1),diff(exp(u)+1,u)=(exp(u)),integrate(1/(t*(t-1)),t),u-ln(exp(u)+1)]'),
    ('u', '3'), ('purge(u)', '3'),
    # A consumer can read each step with one subscript, even when a sum
    # combines a substitution and a separate integral.
    ('intsteps(2*x^3*(x^2+2)^4+1/sqrt(x^2+2),x)',
     'list[u=(x^2+2),diff(x^2+2,x)=(2*x),integrate(u^5-2*u^4,u),integrate(1/sqrt(x^2+2),x),'
     '(x^2+2)^6/6-2*(x^2+2)^5/5+asinh(x/sqrt(2))]'),
    ('intsteps(list[x,2*x+1],x,0,1)',
     'list[[integrate(x,x,0,1),integrate(2*x+1,x,0,1)],[x^2/2,x^2+x],[1/2,2]]'),
    ('intsteps([x*sqrt(x-2),x^2],x,2,6)',
     'list[u=(sqrt(x-2)),diff(sqrt(x-2),x)=(1/(2*sqrt(x-2))),integrate(2*u^4+4*u^2,u,0,2),'
     'integrate(x^2,x,2,6),[2*(x-2)^(5/2)/5+4*(x-2)^(3/2)/3,x^3/3],[352/15,208/3]]'),
    ('list[list[1,2,3],4,5]', 'list[list[1,2,3],4,5]'),
    (f'size(intsteps({AREA},x,asinh(1),asinh(3)))', '5'),
    (f'intsteps({AREA},x,asinh(1),asinh(3))[-1]', VALUE),
    ('getans(q):=q[size(q)-1]', '(q)->q[(size(q))-1]'),
    (f'getans(intsteps({AREA},x,asinh(1),asinh(3)))', VALUE),
    ('getans(intsteps(x*sqrt(x-2),x,2,6))', '352/15'),
    ('getans(intsteps(x^2))', 'x^3/3'),
]


FORMS += [(f'intsteps({AREA},x,asinh(1),asinh(3))[{i}]', step)
          for i, step in enumerate(SECTOR_STEPS)]


def examples():
    # All reference functions below run on the host, independently of Giac.
    yield '3*x^2-4*x+1', lambda x: 3*x*x-4*x+1
    yield 'x*sqrt(2*x+1)', lambda x: x*sqrt(2*x+1)
    yield '(2*x+3)^5', lambda x: (2*x+3)**5
    yield '(3*x+5)^(-2)', lambda x: (3*x+5)**-2
    yield '1/(x*(x+2))', lambda x: 1/(x*(x+2))
    yield '1/(9-x^2)', lambda x: 1/(9-x*x)
    yield '(2*x+1)/(x^2+x+1)', lambda x: (2*x+1)/(x*x+x+1)
    yield '(3*x+2)/sqrt(x^2+2)', lambda x: (3*x+2)/sqrt(x*x+2)
    yield '1/(4+(2*x-1)^2)', lambda x: 1/(4+(2*x-1)**2)
    yield '1/sqrt(4-x^2)', lambda x: 1/sqrt(4-x*x)
    yield '1/sqrt(x^2+4*x+9)', lambda x: 1/sqrt(x*x+4*x+9)
    yield 'sqrt(4-x^2)', lambda x: sqrt(4-x*x)
    yield 'sqrt(x^2+9)', lambda x: sqrt(x*x+9)
    yield 'ln(5*x+3)', lambda x: log(5*x+3)
    yield 'ln(x)^4', lambda x: log(x)**4
    yield 'asin(x)', asin
    yield 'x*asin(x)', lambda x: x*asin(x)
    yield 'x*asin(-x/2)', lambda x: x*asin(-x/2)
    yield 'atan(2*x)', lambda x: atan(2*x)
    yield 'sin(2*x)*cos(3*x)', lambda x: sin(2*x)*cos(3*x)
    yield 'sin(2*x)*sin(3*x)', lambda x: sin(2*x)*sin(3*x)
    yield 'cos(2*x)*cos(3*x)', lambda x: cos(2*x)*cos(3*x)
    yield '(1+2*sin(x))^2', lambda x: (1+2*sin(x))**2
    yield '(3-2*cos(2*x))^2', lambda x: (3-2*cos(2*x))**2
    yield 'sec(x)*tan(x)', lambda x: tan(x)/cos(x)
    yield 'cosec(x)*cot(x)', lambda x: cos(x)/sin(x)**2
    yield 'sech(x)*tanh(x)', lambda x: tanh(x)/cosh(x)
    yield 'cosech(x)*coth(x)', lambda x: cosh(x)/sinh(x)**2
    yield 'exp(x)^2/2', lambda x: exp(x)**2/2
    yield 'exp(3*x)^2', lambda x: exp(3*x)**2
    yield 'exp(x)^3', lambda x: exp(x)**3
    yield 'exp(2*x)*sin(3*x)', lambda x: exp(2*x)*sin(3*x)
    yield 'exp(-2*x)*cos(3*x+1)', lambda x: exp(-2*x)*cos(3*x+1)
    yield 'exp(x)/(exp(x)+1)', lambda x: exp(x)/(exp(x)+1)
    yield 'ln(x+1)/(x+1)', lambda x: log(x+1)/(x+1)
    yield 'x*atan(2*x)', lambda x: x*atan(2*x)
    yield 'sqrt(x)*ln(x)', lambda x: sqrt(x)*log(x)
    yield 'ln(2*x)/x', lambda x: log(2*x)/x
    yield 'sin(2*x)/(3+cos(2*x))', lambda x: sin(2*x)/(3+cos(2*x))
    yield 'cos(2*x)/(3+sin(2*x))', lambda x: cos(2*x)/(3+sin(2*x))
    yield '1/(1+sin(3*x))', lambda x: 1/(1+sin(3*x))
    yield '1/(1-cos(x))', lambda x: 1/(1-cos(x))
    yield 'x*sec(x)^2', lambda x: x/cos(x)**2
    yield '(3*x+2)*csc(x)^2', lambda x: (3*x+2)/sin(x)**2
    yield 'x*sech(2*x)^2', lambda x: x/cosh(2*x)**2
    yield 'x*csch(x)^2', lambda x: x/sinh(x)**2
    yield '(x*cos(2*x))^2', lambda x: (x*cos(2*x))**2
    yield '(x*exp(-3*x/2))^2', lambda x: (x*exp(-3*x/2))**2
    yield 'sin(x)^2*cos(x)^2', lambda x: (sin(x)*cos(x))**2
    yield AREA, lambda x: (((4*sinh(x)-2)/cosh(x))**2-cosh(x)**2)/2
    for a, b, c in [(1, 3, 1), (-3, 2, 2), (5, -2, 3), (2, 0, -2), (0, 4, 2)]:
        yield (f'(({a}*sinh({c}*x)+({b}))/cosh({c}*x))^2',
               lambda x, a=a, b=b, c=c: ((a*sinh(c*x)+b)/cosh(c*x))**2)
    for name, fn in [('sin',sin), ('cos',cos), ('tan',tan), ('sec',lambda x: 1/cos(x)),
                     ('csc',lambda x: 1/sin(x)), ('sinh',sinh), ('cosh',cosh),
                     ('tanh',tanh), ('sech',lambda x: 1/cosh(x)), ('csch',lambda x: 1/sinh(x))]:
        max_power = 4 if name in ('sin','cos','tan','sec','csc') else 3 if name in ('sinh','cosh') else 2
        for power in range(1,max_power+1):
            yield f'{name}(x)^{power}', lambda x, fn=fn, p=power: fn(x)**p
    for name, fn in [('exp',exp), ('sin',sin), ('cos',cos), ('sinh',sinh), ('cosh',cosh), ('ln',log)]:
        for n in (1, 2, 3):
            yield f'x^{n}*{name}(2*x)', lambda x, fn=fn, n=n: x**n*fn(2*x)


def simpson(f, a, b, n=1024):
    h = (b-a)/n
    return (f(a)+f(b)+math.fsum((4 if j % 2 else 2)*f(a+j*h) for j in range(1,n)))*h/3


def check_integrals(directory, target):
    rows = [(expr, fn, .25, .625) for expr, fn in examples()]
    for a, b in [(-4., -3.), (3., 4.)]:
        rows += [('1/sqrt(x^2-4)', lambda x: 1/sqrt(x*x-4), a, b),
                 ('sqrt(x^2-4)', lambda x: sqrt(x*x-4), a, b),
                 ('1/(x^2-4)', lambda x: 1/(x*x-4), a, b)]
    queries = []
    for expr, _, a, b in rows:
        queries += [f'F:=int({expr},x)', f'approx(subst(F,x={a}))', f'approx(subst(F,x={b}))']
    results = run(directory, target, queries, timeout=60)
    for i, (expr, fn, a, b) in enumerate(rows):
        primitive, left, right = results[3*i:3*i+3]
        expected = simpson(fn, a, b)
        obtained = float(right.answer)-float(left.answer)
        if not math.isclose(obtained, expected, rel_tol=3e-6, abs_tol=3e-7):
            raise AssertionError(f'{expr} -> {primitive.answer}: {obtained} vs {expected}')
    area = run(directory, target, [f'approx({INTEGRAL})'])[0]
    numerical = simpson(lambda x: (((4*sinh(x)-2)/cosh(x))**2-cosh(x)**2)/2,
                        math.asinh(1), math.asinh(3))
    if not math.isclose(float(area.answer), numerical, abs_tol=1e-8):
        raise AssertionError(f'polar area: {area.answer} vs {numerical}')
    # Independently check direct definite integration, including reversal,
    # negative slopes, both denominator families and intervals past a pole.
    direct = []
    for func, fn in [('sec', lambda x: 1/cos(x)), ('csc', lambda x: 1/sin(x)),
                     ('sin', sin), ('cos', cos), ('tan', tan), ('cot', lambda x: cos(x)/sin(x))]:
        for power in (1, 2):
            for k, a, b in [(1, 2, 4), (-2, 2, 1), (1, 11, 9), (-1, 14, 16)]:
                expr = f'approx(int({func}({k}*x)^{power},x,{a}*pi/12,{b}*pi/12))'
                ref = simpson(lambda x: fn(k*x)**power, a*math.pi/12, b*math.pi/12)
                direct.append((expr, ref))
    answers = run(directory, target, [expr for expr, _ in direct], timeout=60)
    for result, (expr, value) in zip(answers, direct):
        if not math.isclose(float(result.answer), value, rel_tol=3e-6, abs_tol=3e-7):
            raise AssertionError(f'{expr} -> {result.answer} vs {value}')
    return len(rows)+1+len(direct)
