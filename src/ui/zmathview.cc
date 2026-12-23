// Read-only formula view for the 384x216 CG50. Layout consumes the parsed
// input or the evaluated result without evaluating the displayed expression.
#include "giacPCH.h"
#include "hyper.h"
#include "mathview.h"
#include <fxcg/display.h>
#include <fxcg/keyboard.h>
#include "main.h"
#include "textGUI.hpp"

namespace giac {
  namespace {
#include "formula_glyphs.h"
    enum {
      pi_glyph = 95,
      infinity_glyph,
      le_glyph,
      ge_glyph,
      ne_glyph,
      arrow_glyph,
      integral_glyph,
      sum_glyph,
      product_glyph,
      dot_glyph,
      theta_glyph,
      times_glyph = theta_glyph + 12,
      italic_start = face_size - 52,
      top = STATUS_AREA_PX,
      footer = top + softkey_y,
      content_top = top + 3,
      content_bottom = footer - 3,
      screen = LCD_WIDTH_PX,
      available = LCD_WIDTH_PX - 16,
      height = content_bottom - content_top,
      ink = 0x10e5,
      teal = 0x036d,
      rule = 0xc698,
      paper = 0xffff,
      max_marks = 1400,
      max_coord = 24000
    };

    inline int larger(int a, int b) {
      return a > b ? a : b;
    }
    inline int smaller(int a, int b) {
      return a < b ? a : b;
    }
    inline int clamp(int n, int high) {
      return n < 0 ? 0 : smaller(n, larger(0, high));
    }

    // Units are pixels relative to a horizontal math axis. A box owns a
    // contiguous range of marks. Moving it never changes the source gen.
    struct box {
      int begin, end, w, up, down;
      explicit box(int start = 0) : begin(start), end(start), w(0), up(0), down(0) {}
    };
    struct mark {
      short x, y, code, dx, dy;
    };

    struct surface {
      unsigned short * vram;
      int first, last;
      // Full rows are a multiple of sixteen RGB565 pixels. SH4 traps on
      // unaligned word stores, so retain the clipped halfword path too.
      __attribute__((section(".mathpaint"), noinline)) void band(int y, int rows,
                                                                 unsigned color) const {
        static_assert(screen % 16 == 0, "whole rows required");
        if ((uintptr_t)vram & 3) {
          rect(0, y, screen, rows, color);
          return;
        }
        typedef unsigned word __attribute__((may_alias));
        word * p = (word *)(vram + y * screen);
        word pair = color | (color << 16);
        for (int n = rows * (screen / 16); n > 0; --n, p += 8) {
          p[0] = p[1] = p[2] = p[3] = pair;
          p[4] = p[5] = p[6] = p[7] = pair;
        }
      }
      __attribute__((section(".mathpaint"))) void rect(int x, int y, int w, int h,
                                                       int color) const {
        int right = smaller(screen, x + w), bottom = smaller(last, y + h);
        x = larger(0, x);
        y = larger(y, first);
        if (right <= x || bottom <= y)
          return;
        for (; y < bottom; ++y) {
          unsigned short * p = vram + y * screen + x;
          for (int i = x; i < right; ++i)
            *p++ = color;
        }
      }
      void stroke(int x, int y, int dx, int dy, int color) const {
        if (!dx || !dy) {
          rect(x + smaller(0, dx), y + smaller(0, dy), __builtin_abs(dx) + 1, __builtin_abs(dy) + 1,
               color);
          return;
        }
        int sx = dx < 0 ? -1 : 1, sy = dy < 0 ? -1 : 1, ax = __builtin_abs(dx),
            ay = __builtin_abs(dy), err = ax - ay;
        for (int n = larger(ax, ay); n >= 0; --n) {
          if (unsigned(x) < screen && y >= first && y < last)
            vram[y * screen + x] = color;
          int e = 2 * err;
          if (e > -ay) {
            err -= ay;
            x += sx;
          }
          if (e < ax) {
            err += ax;
            y += sy;
          }
        }
      }
      __attribute__((section(".mathpaint"))) void paint(const mark & m, int left, int axis,
                                                        const unsigned short * palette) const {
        int x = left + m.x, y = axis + m.y;
        if (m.code < 0) {
          stroke(x, y, m.dx, m.dy, palette[3]);
          return;
        }
        const unsigned char * g = face_bitmap + face_offsets[m.code];
        int w = g[1], h = g[2];
        if (x >= screen || y >= last || x + w <= 0 || y + h <= first)
          return;
        // Expand at most one visible glyph. Block masks omit transparent
        // runs without losing any antialiasing coverage or allocating a cache.
        unsigned char bytes[glyph_bytes];
        int count = (w * h + 3) >> 2;
        if (count > glyph_bytes)
          return;
        const unsigned char * src = g + 4;
        for (int i = 0; i < count;) {
          unsigned mask = *src++;
          int end = smaller(count, i + 8);
          for (; i < end; ++i, mask >>= 1)
            bytes[i] = mask & 1 ? *src++ : 0;
        }
        int start = larger(0, -x), stop = smaller(w, screen - x);
        for (int j = larger(0, first - y); j < h && y + j < last; ++j) {
          unsigned short * p = vram + (y + j) * screen + x + start;
          for (int i = start, k = j * w + start; i < stop; ++i, ++k, ++p) {
            unsigned a = (bytes[k >> 2] >> ((k & 3) * 2)) & 3;
            if (a)
              *p = palette[a];
          }
        }
      }
    };

    struct formula {
      mark * ops;
      int used, depth, visited;
      bool failed;
      const context * ctx;

      formula(mark * buffer, GIAC_CONTEXT)
          : ops(buffer), used(0), depth(0), visited(0), failed(false), ctx(contextptr) {}
      box stop() {
        failed = true;
        return box(used);
      }
      void push(int x, int y, int code, int dx = 0, int dy = 0) {
        if (used >= max_marks || __builtin_abs(x) > max_coord || __builtin_abs(y) > max_coord ||
            __builtin_abs(dx) > max_coord || __builtin_abs(dy) > max_coord) {
          failed = true;
          return;
        }
        mark & m = ops[used++];
        m.x = x;
        m.y = y;
        m.code = code;
        m.dx = dx;
        m.dy = dy;
      }
      void line(int x, int y, int dx, int dy) {
        push(x, y, -1, dx, dy);
      }
      void move(const box & a, int x, int y) {
        if (failed || (!x && !y))
          return;
        for (int i = a.begin; i < a.end; ++i) {
          mark & m = ops[i];
          int nx = m.x + x, ny = m.y + y;
          if (__builtin_abs(nx) > max_coord || __builtin_abs(ny) > max_coord) {
            failed = true;
            return;
          }
          m.x = nx;
          m.y = ny;
        }
      }
      __attribute__((section(".mathpaint"))) box glyph(int index, bool large) {
        box a(used);
        if (index < 0 || index >= face_size)
          return stop();
        index += large ? face_size : 0;
        const unsigned char * g = face_bitmap + face_offsets[index];
        int rise = g[3] - 32;
        if (g[1])
          push((g[0] - g[1]) / 2, -rise, index);
        a.end = used;
        a.w = g[0];
        a.up = larger(0, rise);
        a.down = larger(0, g[2] - rise);
        return a;
      }
      void append(box & a, const box & b, int gap = 0, int dy = 0) {
        if (failed)
          return;
        move(b, a.w + gap, dy);
        a.w += gap + b.w;
        a.end = b.end;
        a.up = larger(a.up, b.up - dy);
        a.down = larger(a.down, b.down + dy);
        if (a.w > max_coord || a.up + a.down > max_coord)
          failed = true;
      }
      box word(const char * s, bool large = false, bool variable = false) {
        box a(used);
        for (; *s && !failed; ++s) {
          int k = (unsigned char)*s;
          if (k < 32 || k > 126)
            return stop();
          int i = k - 32;
          if (variable && k >= 'a' && k <= 'z')
            i = italic_start + 26 + k - 'a';
          if (variable && k >= 'A' && k <= 'Z')
            i = italic_start + k - 'A';
          append(a, glyph(i, large));
        }
        return a;
      }
      box sign(char op, bool large) {
        box a(used);
        int m = large ? 6 : 4;
        a.w = 2 * m + 3;
        a.up = m + 1;
        a.down = m + 1;
        if (op == '=' || op == '-' || op == '+') {
          line(1, op == '=' ? -2 : 0, 2 * m, 0);
          if (op == '=')
            line(1, 2, 2 * m, 0);
          if (op == '+')
            line(m + 1, -m, 0, 2 * m);
        } else
          return glyph(op - 32, large);
        a.end = used;
        return a;
      }
      __attribute__((section(".mathpaint"))) box fence(box a, char ch, bool large) {
        int w = ch == '|' ? 4 : large ? 8 : 6;
        int t = larger(a.up + 1, large ? 9 : 7), b = larger(a.down + 1, large ? 7 : 5);
        move(a, w, 0);
        for (int side = 0; side < 2; side++) {
          int x = side ? a.w + 2 * w - 2 : 1, d = side ? -1 : 1;
          if (ch == '(') {
            int curve = smaller(w - 3, (t + b) / 4);
            line(x, -t + curve, 0, t + b - 2 * curve);
            line(x, -t + curve, d * 2, -curve + 1);
            line(x + d * 2, -t + 1, d * (w - 5), -1);
            line(x, b - curve, d * 2, curve - 1);
            line(x + d * 2, b - 1, d * (w - 5), 1);
          } else {
            line(x, -t, 0, t + b);
            if (ch == '[') {
              line(x, -t, d * (w - 3), 0);
              line(x, b, d * (w - 3), 0);
            }
          }
        }
        a.w += 2 * w;
        a.up = t;
        a.down = b + 1;
        a.end = used;
        return a;
      }
      box fraction_box(box a, const box & b) {
        int w = larger(a.w, b.w) + 6;
        move(a, (w - a.w) / 2, -a.down - 3);
        move(b, (w - b.w) / 2, b.up + 4);
        line(0, 0, w - 1, 0);
        a.w = w;
        a.up += a.down + 3;
        a.down = b.up + b.down + 4;
        a.end = used;
        return a;
      }
      __attribute__((section(".mathpaint"))) box root(box a, box index, bool large) {
        int hook = large ? 13 : 10;
        int x = larger(hook, index.w + hook / 2);
        int low = a.down + 1, high = larger(a.up + 3, large ? 11 : 8);
        move(a, x + 1, 0);
        move(index, x - hook / 2 - index.w, -index.down - 2);
        line(x - hook, 0, 2, -1);
        line(x - hook + 2, -1, hook / 3, low + 1);
        line(x - hook + 2 + hook / 3, low, hook - 2 - hook / 3, -high - low);
        line(x, -high, a.w + 2, 0);
        a.w += x + 4;
        a.up = larger(high + 1, index.up + index.down + 3);
        a.down = low + 1;
        a.end = used;
        return a;
      }
      box power(box base, const box & exponent, bool large) {
        int rise = larger(base.up - 2, large ? 6 : 5) + exponent.down;
        append(base, exponent, 1, -rise);
        return base;
      }
      box bounds(box symbol, const box & lo, const box & hi, bool integral) {
        if (integral) {
          int x = symbol.w + 1;
          move(lo, x - 3, lo.up + 5);
          move(hi, x, -hi.down - 7);
          symbol.w = x + larger(lo.w, hi.w);
          symbol.down = larger(symbol.down, lo.up + lo.down + 5);
          symbol.up = larger(symbol.up, hi.up + hi.down + 7);
        } else {
          int w = larger(symbol.w, larger(lo.w, hi.w));
          move(symbol, (w - symbol.w) / 2, 0);
          move(lo, (w - lo.w) / 2, symbol.down + lo.up + 2);
          move(hi, (w - hi.w) / 2, -symbol.up - hi.down - 2);
          symbol.w = w;
          symbol.up += hi.up + hi.down + 2;
          symbol.down += lo.up + lo.down + 2;
        }
        symbol.end = used;
        return symbol;
      }
      box layout(const gen & g, bool large, int precedence = 0) {
        if (failed || depth >= 28 || ++visited > 800 || ctrl_c || interrupted)
          return stop();
        ++depth;
        box a = expression(g, large, precedence);
        --depth;
        return a;
      }
      box expression(const gen & g, bool large, int precedence);
      box function(const gen & g, bool large, int precedence);
      box sequence(const vecteur & v, bool large, bool rows);
      box matrix(const vecteur & v, bool large);
      box cases(const vecteur & v, bool large);
      box series(const vecteur & v, bool large, bool product, bool wrap);
      box calculus(const unary_function_ptr & op, const vecteur & v, bool large);
    };

    // Each cell is measured once. All rows share the same column centres.
    // Keep the column and row arrays out of every recursive scalar frame.
    __attribute__((noinline)) box formula::matrix(const vecteur & v, bool large) {
      const int max_dim = 14;
      int rows = v.size(), cols = v.front()._VECTptr->size();
      if (rows > max_dim || cols > max_dim || !cols || rows * cols > 120)
        return stop();
      int widths[max_dim] = {0}, tops[max_dim] = {0}, bottoms[max_dim] = {0};
      // Retain only the mark range and width, not a second layout tree.
      // The CAS allocator can return null on a busy calculator.
      struct cell {
        short begin, end, width;
      };
      cell * cells = (cell *)malloc(rows * cols * sizeof(cell));
      if (!cells)
        return stop();
      box a(used);
      const int pad = large ? 5 : 3;
      int gap = 0;
      for (int i = 0; i < rows && !failed; ++i) {
        for (int j = 0; j < cols && !failed; ++j) {
          box b = layout((*v[i]._VECTptr)[j], large);
          if (b.w > max_coord) {
            failed = true;
            break;
          }
          cell & data = cells[i * cols + j];
          data.begin = b.begin;
          data.end = b.end;
          data.width = b.w;
          widths[j] = larger(widths[j], b.w);
          // Keep punctuation outside the cell so a short entry and a
          // wide fraction in the same column share one separator position.
          if (j + 1 < cols) {
            box comma = glyph(',' - 32, large);
            gap = comma.w + 2 * pad;
            b.up = larger(b.up, comma.up);
            b.down = larger(b.down, comma.down);
          }
          tops[i] = larger(tops[i], b.up);
          bottoms[i] = larger(bottoms[i], b.down);
        }
      }
      int total = (rows - 1) * 7;
      for (int i = 0; i < rows; ++i)
        total += tops[i] + bottoms[i];
      a.up = total / 2;
      a.down = total - a.up;
      int y = -a.up;
      for (int i = 0; i < rows && !failed; ++i) {
        int x = 3;
        y += tops[i];
        for (int j = 0; j < cols; ++j) {
          int slot = i * cols + j;
          const cell & data = cells[slot];
          box b(data.begin);
          b.end = data.end;
          move(b, x + (widths[j] - data.width) / 2, y);
          if (j + 1 < cols) {
            box comma(data.end);
            comma.end = cells[slot + 1].begin;
            move(comma, x + widths[j] + pad, y);
          }
          x += widths[j] + gap;
        }
        a.w = x - gap + 3;
        y += bottoms[i] + 7;
      }
      free(cells);
      a.end = used;
      return fence(a, '[', large);
    }

    box formula::sequence(const vecteur & v, bool large, bool rows) {
      box a(used);
      int x = 0, axis = 0;
      for (unsigned i = 0; i < v.size() && !failed; ++i) {
        box b = layout(v[i], large);
        if (i + 1 < v.size())
          append(b, word(",", large), 1);
        if (rows && i && x + b.w > available - 18) {
          x = 2;
          axis = a.down + b.up + 8;
        }
        move(b, x, axis);
        a.up = larger(a.up, b.up - axis);
        a.down = larger(a.down, b.down + axis);
        a.w = larger(a.w, x + b.w);
        a.end = used;
        x += b.w + 4;
      }
      return a;
    }

    bool starts_negative(const gen & g) {
      return g.is_symb_of_sommet(at_neg) || (g.type == _INT_ && !g.subtype && g.val < 0) ||
             (g.type == _FRAC && g._FRACptr->num.type == _INT_ && g._FRACptr->num.val < 0);
    }

    // G sees the literal division before the CAS turns it into a fraction.
    // Recognize just 1/2 by structure without evaluating either operand.
    bool half_power(const gen & exponent) {
      if (!exponent.is_symb_of_sommet(at_division))
        return exponent == plus_one_half;
      const gen & pair = exponent._SYMBptr->feuille;
      if (pair.type != _VECT || pair._VECTptr->size() != 2)
        return false;
      const gen &num = pair._VECTptr->front(), &den = pair._VECTptr->back();
      return num.type == _INT_ && !num.subtype && num.val == 1 && den.type == _INT_ &&
             !den.subtype && den.val == 2;
    }

    box formula::series(const vecteur & v, bool large, bool product, bool wrap) {
      if (v.empty())
        return stop();
      // A trailing reciprocal is the common representation of a quotient.
      // Keep the denominator intact, even when the numerator is a sum.
      unsigned count = v.size();
      bool divide = product && count >= 2 && v.back().is_symb_of_sommet(at_inv);
      if (divide)
        --count;
      box a(used);
      int x = 0, axis = 0;
      for (unsigned i = 0; i < count && !failed; ++i) {
        const gen & t = v[i];
        box item(used);
        if (i) {
          if (!product && !starts_negative(t))
            append(item, sign('+', large));
          if (product) {
            const gen & l = v[i - 1];
            bool numeric = l.is_integer() || l.type == _FRAC ||
                           (i == 2 && v[0].is_integer() && l.is_symb_of_sommet(at_inv));
            bool letter =
                t.type == _IDNT || (t.type == _SYMB && !t.is_symb_of_sommet(at_inv) &&
                                    !t.is_symb_of_sommet(at_neg) && !t.is_symb_of_sommet(at_pow));
            if (t.is_symb_of_sommet(at_pow)) {
              const gen & f = t._SYMBptr->feuille;
              if (f.type == _VECT && f._VECTptr->size() == 2)
                letter = f._VECTptr->front().type == _IDNT || half_power(f._VECTptr->back());
            }
            if (!numeric || !letter)
              append(item, glyph(dot_glyph, large));
          }
        }
        box term = layout(t, large, product ? (i ? 4 : 3) : 2);
        // The parser may retain k * inv(d) * f. Group just the adjacent
        // integer pair, preserving all remaining factors and their order.
        if (product && !i && count > 2 && t.is_integer() && v[1].is_symb_of_sommet(at_inv)) {
          const gen & d = v[1]._SYMBptr->feuille;
          if (d.is_integer() && !is_exactly_zero(d)) {
            term = fraction_box(term, layout(d, large));
            ++i;
          }
        }
        append(item, term, item.w ? 2 : 0);
        if (i && wrap && !product && x + item.w > available) {
          x = 10;
          axis = a.down + item.up + 7;
        }
        move(item, x, axis);
        a.up = larger(a.up, item.up - axis);
        a.down = larger(a.down, item.down + axis);
        a.w = larger(a.w, x + item.w);
        a.end = used;
        x += item.w + (product ? 1 : 3);
      }
      if (divide) {
        box b = layout(v.back()._SYMBptr->feuille, large);
        a = fraction_box(a, b);
      }
      return a;
    }

    box formula::calculus(const unary_function_ptr & op, const vecteur & v, bool large) {
      if (op == at_derive) {
        box a = word("d", large);
        if (v.size() == 3)
          a = power(a, layout(v[2], false), large);
        box b = word("d", large);
        append(b, layout(v[1], large, 5), 1);
        if (v.size() == 3)
          b = power(b, layout(v[2], false), large);
        a = fraction_box(a, b);
        append(a, fence(layout(v[0], large), '(', large), 2);
        return a;
      }
      bool integral = op == at_integrate, limit = op == at_limit;
      box a = limit ? word("lim", large)
                    : glyph(integral       ? integral_glyph
                            : op == at_sum ? sum_glyph
                                           : product_glyph,
                            true);
      if (v.size() >= 3) {
        box lo(used);
        if (!integral) {
          append(lo, layout(v[1], false));
          append(lo, limit ? glyph(arrow_glyph, false) : sign('=', false), 1);
        }
        append(lo, layout(v[2], false), 1);
        if (limit && v.size() == 4) {
          if (v[3] != 1 && v[3] != -1)
            return stop();
          lo = power(lo, sign(v[3] == 1 ? '+' : '-', false), false);
        }
        box hi(used);
        if (!limit && v.size() == 4)
          hi = layout(v[3], false);
        a = bounds(a, lo, hi, integral);
      }
      append(a, layout(v[0], large, 3), 4);
      if (integral) {
        append(a, word("d", large), 5);
        append(a, layout(v[1], large, 5), 1);
      }
      return a;
    }

    // Lay out the two columns without evaluating any condition or branch.
    box formula::cases(const vecteur & v, bool large) {
      if (v.size() < 3 || !(v.size() & 1) || v.size() > 9 || depth > 8)
        return stop();
      box a(used), rows[5], tests[5];
      int count = int(v.size() / 2) + 1, width = 0, total = 0;
      for (int i = 0; i < count; ++i) {
        bool last = i + 1 == count;
        const gen & val = v[2 * i + (last ? 0 : 1)];
        rows[i] = val == undef ? word("undefined", false) : layout(val, large);
        tests[i] = word(last ? "otherwise" : "if", false);
        if (!last)
          append(tests[i], layout(v[2 * i], false), 5);
        width = larger(width, rows[i].w);
        total += larger(rows[i].up, tests[i].up) + larger(rows[i].down, tests[i].down) + 7;
      }
      total -= 7;
      a.up = total / 2 + 2;
      a.down = total - a.up + 4;
      int y = -a.up + 2;
      for (int i = 0; i < count; ++i) {
        y += larger(rows[i].up, tests[i].up);
        move(rows[i], 15, y);
        move(tests[i], width + 27, y);
        a.w = larger(a.w, width + 27 + tests[i].w);
        y += larger(rows[i].down, tests[i].down) + 7;
      }
      for (int side = -1; side <= 1; side += 2) {
        int h = (side < 0 ? a.up : a.down) - 1;
        line(0, 0, 4, side * 2);
        line(4, side * 2, 2, side * 3);
        line(6, side * 5, 0, side * (h - 9));
        line(6, side * (h - 4), 2, side * 3);
        line(8, side * (h - 1), 4, side);
      }
      a.end = used;
      return a;
    }

    box formula::function(const gen & g, bool large, int precedence) {
      const unary_function_ptr & op = g._SYMBptr->sommet;
      const gen & arg = g._SYMBptr->feuille;
      const vecteur * args = arg.type == _VECT ? arg._VECTptr : 0;
      unsigned n = args ? args->size() : 0;
      box a(used);
      if (op == at_plus && !args && arg == unsigned_inf) {
        a = sign('+', large);
        append(a, glyph(infinity_glyph, large), 1);
        return a;
      }
      if ((op == at_when || op == at_piecewise) && args) {
        a = cases(*args, large);
        return precedence >= 2 ? fence(a, '(', large) : a;
      }
      if (op == at_sqrt || op == at_abs) {
        a = layout(arg, large);
        if (op == at_abs)
          return fence(a, '|', large);
        return root(a, box(used), large);
      }
      if (op == at_exp) {
        a = word("e", large, true);
        a = power(a, layout(arg, false), large);
        return precedence > 4 ? fence(a, '(', large) : a;
      }
      if (op == at_neg) {
        a = sign('-', large);
        append(a, layout(arg, large, 3), 1);
        return precedence > 3 ? fence(a, '(', large) : a;
      }
      if (op == at_inv) {
        a = word("1", large);
        return fraction_box(a, layout(arg, large));
      }
      if (op == at_factorial) {
        a = layout(arg, large, 5);
        append(a, word("!", large), 1);
        return a;
      }
      if (op == at_plus || op == at_prod) {
        if (!args)
          return stop();
        bool mul = op == at_prod;
        a = series(*args, large, mul, depth == 1);
        return precedence > (mul ? 3 : 2) ? fence(a, '(', large) : a;
      }
      // An inline map argument is a parameter, a placeholder and a body.
      // Read the tree directly. The CAS program helper evaluates the body.
      if (op == at_program && n == 3 && is_exactly_zero((*args)[1])) {
        const gen & params = args->front();
        if (params.type != _VECT || params.subtype != _SEQ__VECT || params._VECTptr->size() != 1 ||
            params._VECTptr->front().type != _IDNT || args->back().type == _VECT)
          return stop();
        a = layout(params._VECTptr->front(), large);
        append(a, glyph(arrow_glyph, large), 3);
        append(a, layout(args->back(), large, 1), 3);
        return precedence ? fence(a, '(', large) : a;
      }
      if (n == 2) {
        const gen &left = args->front(), &right = args->back();
        if (op == at_sto && right.type == _IDNT) {
          a = layout(right, large);
          append(a, word(":=", large), 3);
          append(a, layout(left, large), 3);
          return precedence ? fence(a, '(', large) : a;
        }
        if (op == at_division) {
          a = layout(left, large);
          a = fraction_box(a, layout(right, large));
          return precedence >= 5 ? fence(a, '(', large) : a;
        }
        if (op == at_surd || op == at_NTHROOT) {
          a = layout(op == at_surd ? left : right, large);
          return root(a, layout(op == at_surd ? right : left, false), large);
        }
        if (op == at_pow) {
          if (half_power(right)) {
            a = layout(left, large);
            return root(a, box(used), large);
          }
          // Keep inverse functions unambiguous: only positive integer powers.
          if (right.type == _INT_ && !right.subtype && right.val >= 2 && left.type == _SYMB) {
            const unary_function_ptr & fn = left._SYMBptr->sommet;
            if (fn == at_sin || fn == at_cos || fn == at_tan || fn == at_sinh || fn == at_cosh ||
                fn == at_tanh || fn == at_sech) {
              a = word(fn.ptr()->s, large);
              a = power(a, layout(right, false), large);
              append(a, fence(layout(left._SYMBptr->feuille, large), '(', large), 1);
              return precedence > 4 ? fence(a, '(', large) : a;
            }
          }
          a = layout(left, large, 5);
          a = power(a, layout(right, false), large);
          return precedence > 4 ? fence(a, '(', large) : a;
        }
        if (op == at_binary_minus) {
          a = layout(left, large, 2);
          box minus = sign('-', large);
          append(minus, layout(right, large, 3), 3);
          if (depth == 1 && a.w + minus.w + 3 > available) {
            move(minus, 8, a.down + minus.up + 7);
            a.down += minus.up + minus.down + 7;
            a.end = used;
            a.w = larger(a.w, minus.w + 8);
          } else
            append(a, minus, 3);
          return precedence > 2 ? fence(a, '(', large) : a;
        }
        int cmp = op == at_equal              ? '=' - 32
                  : op == at_inferieur_strict ? '<' - 32
                  : op == at_superieur_strict ? '>' - 32
                  : op == at_inferieur_egal   ? le_glyph
                  : op == at_superieur_egal   ? ge_glyph
                  : op == at_different        ? ne_glyph
                                              : -1;
        if (cmp >= 0) {
          a = layout(left, large, 2);
          append(a, cmp == '=' - 32 ? sign('=', large) : glyph(cmp, large), 3);
          append(a, layout(right, large, 1), 3);
          return precedence > 1 ? fence(a, '(', large) : a;
        }
        // One-based modes store adjusted indices. Preserve the typed
        // indices there through the original text fallback.
        if ((op == at_of && left.type == _IDNT) || (op == at_at && !array_start(ctx))) {
          a = layout(left, large, 5);
          box b = right.type == _VECT && right.subtype == _SEQ__VECT
                      ? sequence(*right._VECTptr, large, false)
                      : layout(right, large);
          append(a, fence(b, op == at_at ? '[' : '(', large), 1);
          return a;
        }
      }
      // The input is not evaluated. Integral aliases therefore still carry
      // their original operator and do not yet have a list of result pages.
      bool integral =
          op == at_integrate || op == at_intsteps || (op == at_int && xcas_mode(ctx) != 3);
      if ((integral && (n == 2 || n == 4)) || ((op == at_sum || op == at_product) && n == 4) ||
          (op == at_limit && (n == 3 || n == 4)) ||
          (op == at_derive &&
           (n == 2 || (n == 3 && args->back().type == _INT_ && args->back().val > 0)))) {
        if ((*args)[1].type != _IDNT)
          return stop();
        a = calculus(integral ? *at_integrate : op, *args, large);
        return precedence >= 3 ? fence(a, '(', large) : a;
      }
      if (!op.ptr() || op.ptr()->printsommet || !op.ptr()->s)
        return stop();
      const char * name = op.ptr()->s;
      if (!*name || !isalpha((unsigned char)*name))
        return stop();
      a = word(name, large);
      box b =
          args && arg.subtype == _SEQ__VECT ? sequence(*args, large, false) : layout(arg, large);
      append(a, fence(b, '(', large), 1);
      return a;
    }

    box formula::expression(const gen & g, bool large, int precedence) {
      if (g.type == _SYMB)
        return function(g, large, precedence);
      if (g.type == _VECT) {
        const vecteur & v = *g._VECTptr;
        if (g.subtype != 0 && g.subtype != _LIST__VECT && g.subtype != _MATRIX__VECT &&
            g.subtype != _SEQ__VECT && g.subtype != _VECTOR__VECT && g.subtype != _SET__VECT)
          return stop();
        if (g.subtype != _SEQ__VECT && g.subtype != _SET__VECT && !v.empty() &&
            v.front().type == _VECT && ckmatrix(g))
          return matrix(v, large);
        if (g.subtype == _SET__VECT) {
          box a = word("{", large);
          append(a, sequence(v, large, false), 2);
          append(a, word("}", large), 2);
          return a;
        }
        return fence(sequence(v, large, depth == 1), g.subtype == _SEQ__VECT ? '(' : '[', large);
      }
      if (g.type == _FRAC) {
        const gen & num = g._FRACptr->num;
        bool neg = num.type == _INT_ && num.val < 0 && !num.subtype;
        box a(used);
        if (neg)
          a = sign('-', large);
        box b = neg ? layout(-num, large) : layout(num, large);
        b = fraction_box(b, layout(g._FRACptr->den, large));
        append(a, b, neg ? 1 : 0);
        return precedence >= 5 || (neg && precedence >= 4) ? fence(a, '(', large) : a;
      }
      if (g.type == _IDNT) {
        const char * s = g._IDNTptr->id_name;
        if (!strcmp(s, "pi"))
          return glyph(pi_glyph, large);
        if (!strcmp(s, "infinity"))
          return glyph(infinity_glyph, large);
        const char * const greek[] = {"theta", "alpha", "beta", "gamma", "delta", "lambda",
                                      "mu",    "sigma", "phi",  "omega", "Delta"};
        for (unsigned i = 0; i < sizeof(greek) / sizeof(*greek); i++)
          if (!strcmp(s, greek[i]))
            return glyph(theta_glyph + i, large);
        if (!*s || *s == ' ' || *s == '_')
          return stop();
        const char * sub = strchr(s, '_');
        if (sub && sub != s && sub[1] && !strchr(sub + 1, '_')) {
          box a = word(string(s, sub - s).c_str(), large, sub == s + 1);
          append(a, word(sub + 1, false), 0, large ? 7 : 5);
          return a;
        }
        return word(s, large, !s[1]);
      }
      if (g.type == _CPLX) {
        const gen &re = *g._CPLXptr, &im = *(g._CPLXptr + 1);
        box a(used);
        bool real = !is_exactly_zero(re), neg = starts_negative(im);
        if (real)
          append(a, layout(re, large, 2));
        if (real && !neg)
          append(a, sign('+', large), 3);
        if (im == -1)
          append(a, sign('-', large), real ? 3 : 0);
        else if (im != 1)
          append(a, layout(im, large, 3), real ? 3 : 0);
        append(a, word("i", large, true), 1);
        return precedence > (real ? 2 : 3) ? fence(a, '(', large) : a;
      }
      if (g.type != _INT_ && g.type != _ZINT && g.type != _REAL && g.type != _DOUBLE_ &&
          g.type != _FLOAT_)
        return stop();
      string s = g.print(ctx);
      if (s.empty() || s.size() > 384)
        return stop();
      box a(used);
      const char * digits = s.c_str();
      if (*digits == '-') {
        a = sign('-', large);
        ++digits;
      }
      // Keep all displayed significant digits. The CAS prints e.g.
      // .915e-1, which can otherwise be mistaken for an Euler constant.
      const char * exponent = g.type == _DOUBLE_ ? strchr(digits, 'e') : 0;
      if (exponent && digits[0] == '.' && exponent > digits + 1) {
        const char * p = exponent + 1;
        bool neg = *p == '-';
        if (neg || *p == '+')
          ++p;
        int k = 0;
        while (*p >= '0' && *p <= '9' && k < 1000)
          k = k * 10 + *p++ - '0';
        if (*p || k > 999)
          return stop();
        k = neg ? -k : k;
        string mantissa(digits + 1, exponent - digits - 1);
        if (k <= 0 && k >= -3)
          mantissa = string("0.") + string(-k, '0') + mantissa;
        else if (k > 0 && k <= int(mantissa.size())) {
          if (k != int(mantissa.size()))
            mantissa.insert(k, ".");
        } else {
          if (mantissa.size() > 1)
            mantissa.insert(1, ".");
          append(a, word(mantissa.c_str(), large));
          append(a, glyph(times_glyph, large), 2);
          box ten = word("10", large);
          append(a, power(ten, layout(gen(k - 1), false), large), 2);
          return precedence > 3 ? fence(a, '(', large) : a;
        }
        append(a, word(mantissa.c_str(), large));
      } else {
        if (*digits == '.')
          append(a, word("0", large));
        append(a, word(digits, large));
      }
      return precedence > 3 && s[0] == '-' ? fence(a, '(', large) : a;
    }

    const unsigned short black[] = {paper, 0xad76, 0x634d, ink};
    box plain(formula & f, const gen & value, const char * source, bool large) {
      const string text = source ? string(source) : value.print(f.ctx);
      if (text.empty() || text.size() > max_marks)
        return f.stop();
      box a(f.used);
      int x = 0, y = 0;
      for (unsigned j = 0; j < text.size() && !f.failed; ++j) {
        int ch = (unsigned char)text[j];
        if (ch == '\r')
          continue;
        if (ch == '\n') {
          x = 0;
          y += large ? 24 : 18;
          continue;
        }
        if (ch < 32 || ch > 126)
          return f.stop();
        box t = f.glyph(ch - 32, large);
        if (x + t.w > available) {
          x = 0;
          y += large ? 24 : 18;
        }
        f.move(t, x, y);
        a.w = larger(a.w, x + t.w);
        a.up = larger(a.up, t.up - y);
        a.down = larger(a.down, t.down + y);
        a.end = f.used;
        x += t.w;
      }
      return a;
    }
    void scrollbar(surface & s, int offset, int length, int view, bool vertical) {
      if (length <= view)
        return;
      int bar = larger(8, view * view / length);
      int pos = (view - bar) * offset / (length - view);
      if (vertical) {
        s.rect(screen - 4, content_top, 2, view, rule);
        s.rect(screen - 4, content_top + pos, 2, bar, teal);
      } else {
        s.rect(8, content_bottom, view, 2, rule);
        s.rect(8 + pos, content_bottom, bar, 2, teal);
      }
    }

    // Only the result of an actual intsteps call is a lesson. A list with
    // two or three elements can also represent an ordinary vector.
    bool lesson_result(const gen & request, const gen & result) {
      const gen * call = &request;
      if (request.is_symb_of_sommet(at_sto)) {
        const gen & arg = request._SYMBptr->feuille;
        if (arg.type != _VECT || arg._VECTptr->size() != 2)
          return false;
        call = &arg._VECTptr->front();
      }
      return call->is_symb_of_sommet(at_intsteps) && result.type == _VECT &&
             result.subtype == _LIST__VECT &&
             (result._VECTptr->size() == 2 || result._VECTptr->size() == 3);
    }

    // A lesson has at most 32 working lines, a primitive and a value.
    // Fit the one- or two-digit numbers in the first native soft key.
    char * page_number(char * p, int n) {
      if (n >= 10)
        *p++ = '0' + n / 10;
      *p++ = '0' + n % 10;
      return p;
    }

    bool present(formula & f, const gen & request, const gen & result, const gen * labels,
                 bool editable, const char * source) {
      const vecteur * lesson = !source && lesson_result(request, result) ? result._VECTptr : 0;
      const vecteur * work = 0;
      if (lesson && lesson->front().type == _VECT && lesson->front().subtype == _LIST__VECT &&
          !lesson->front()._VECTptr->empty() && lesson->front()._VECTptr->size() <= 32)
        work = lesson->front()._VECTptr;
      int extra = work ? int(work->size()) - 1 : 0;
      int pages = lesson ? int(lesson->size()) + extra : 1;
      int page = 0, mode = 0, x = 0, y = 0;
      bool raw = false, fallback = false, rebuild = true;
      char menu[48];
      box layout;
      surface s = {(unsigned short *)GetVRAMAddress(), top, LCD_HEIGHT_PX};
      if (!s.vram)
        return false;
      for (;;) {
        int index = larger(0, page - extra);
        const gen & item = !lesson ? result : work && !index ? (*work)[page] : (*lesson)[index];
        if (rebuild) {
          fallback = false;
          f.failed = false;
          f.used = f.visited = 0;
          bool big = mode >= 0;
          const gen & shown = labels ? *labels : item;
          layout = raw ? plain(f, item, source, big) : f.layout(shown, big);
          if (!raw && !mode && !f.failed &&
              (layout.w > available || layout.up + layout.down > height)) {
            f.used = f.visited = 0;
            layout = f.layout(shown, false);
          }
          if (f.failed && !raw && (lesson || source)) {
            f.failed = false;
            f.used = f.visited = 0;
            layout = plain(f, item, source, false);
            fallback = true;
          }
          if (f.failed || !layout.w)
            return false;
          // Native Cas50 PrintMini draws all six soft keys. The page index
          // shares the previous-page key, leaving the full canvas for math.
          strcpy(menu, pages > 1 ? "<      | Next |" : " Auto  | Copy |");
          if (pages > 1) {
            char * p = page_number(menu + 2, page + 1);
            *p++ = '/';
            page_number(p, pages);
          }
          strcat(menu, editable ? " Edit  |" : "       |");
          strcat(menu, (raw || fallback) ? " Math |" : " Text |");
          strcat(menu, " Size-|Size+");
          x = y = 0;
          rebuild = false;
        }
        int h = layout.up + layout.down;
        x = clamp(x, layout.w - available);
        y = clamp(y, h - height);
        s.band(top, LCD_HEIGHT_PX - top, paper);
        s.first = content_top;
        s.last = content_bottom;
        int left = 8 + larger(0, (available - layout.w) / 2) - x;
        int axis = content_top + layout.up + larger(0, (height - h) / 2) - y;
        for (int i = 0; i < layout.end; ++i)
          s.paint(f.ops[i], left, axis, black);
        s.first = top;
        s.last = LCD_HEIGHT_PX;
        scrollbar(s, x, layout.w, available, false);
        scrollbar(s, y, h, height, true);
        int key = 0;
        casiostatus(0, 0, 0, 0);
        // A held G key repeats while the input preview is already visible.
        do {
          if (in_ckgetkey(&key, 1, menu, menu, menu, equation_menu_bg) < 0)
            return true;
        } while (source && key == KEY_CHAR_FRAC);
        if (key == KEY_CTRL_EXIT || key == KEY_CTRL_AC)
          return true;
        if (key == KEY_CTRL_EXE) {
          if (!source)
            sto(result, gen("last", f.ctx), f.ctx);
          return true;
        }
        if (editable && (key == KEY_CTRL_F3 || key == KEY_CHAR_STORE))
          return false;
        if (key == KEY_CTRL_CLIP || (pages == 1 && key == KEY_CTRL_F2)) {
          copy_clipboard(source ? string(source) : item.print(f.ctx), true, true);
          continue;
        }
        if (key == KEY_CTRL_F4) {
          raw = !(raw || fallback);
          rebuild = true;
        }
        if (key == KEY_CTRL_F5 || key == KEY_CHAR_MINUS) {
          mode = -1;
          rebuild = true;
        }
        if (key == KEY_CTRL_F6 || key == KEY_CHAR_PLUS) {
          mode = 1;
          rebuild = true;
        }
        if (pages == 1 && key == KEY_CTRL_F1) {
          mode = 0;
          raw = false;
          rebuild = true;
        }
        if (key == KEY_CTRL_LEFT)
          x -= 48;
        if (key == KEY_CTRL_RIGHT)
          x += 48;
        if (key == KEY_SHIFT_LEFT)
          x = 0;
        if (key == KEY_SHIFT_RIGHT)
          x = layout.w;
        if (key == KEY_CTRL_UP)
          y -= 36;
        if (key == KEY_CTRL_DOWN)
          y += 36;
        if (pages > 1) {
          int next = page;
          if (key == KEY_CTRL_F1 || key == KEY_CTRL_PAGEUP)
            next = (page + pages - 1) % pages;
          if (key == KEY_CTRL_F2 || key == KEY_CTRL_PAGEDOWN)
            next = (page + 1) % pages;
          if (next != page) {
            page = next;
            rebuild = true;
          }
        } else {
          if (key == KEY_CTRL_PAGEUP)
            y = 0;
          if (key == KEY_CTRL_PAGEDOWN)
            y = h;
        }
      }
    }
  } // namespace

  bool math_view(const gen & request, const gen & result, GIAC_CONTEXT, const gen * labels,
                 bool editable, const char * source) {
    if (!editable && !source && !lesson_result(request, result))
      return false;
    mark * items = (mark *)malloc(max_marks * sizeof(mark));
    if (!items)
      return false;
    formula f(items, contextptr);
    bool handled = present(f, request, result, labels, editable, source);
    free(items);
    return handled;
  }
} // namespace giac
