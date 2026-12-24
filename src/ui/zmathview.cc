// Read-only formula view for the 384x216 CG50. Layout consumes the parsed
// input or the evaluated result without evaluating the displayed expression.
#include "giacPCH.h"
#include "hyper.h"
#include "mathview.h"
#include "mathpixels.h"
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
      times_glyph = theta_glyph + 11,
      italic_start = face_size - 52,
      top = STATUS_AREA_PX,
      footer = top + softkey_y,
      content_top = top + 3,
      content_bottom = footer - 3,
      screen = LCD_WIDTH_PX,
      available = LCD_WIDTH_PX - 16,
      height = content_bottom - content_top,
      ink = 0x10e5,
      normal_scale = 256,
      zoom_step = 8,
      min_scale = 96,
      max_scale = 1024,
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

    // Keep the original layout in 24 px design units. Adjacent strokes
    // share scaled endpoints even when their lengths are fractional.
    inline int scaled(int n, int scale) {
      return (n * scale + 128) >> 8;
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
      int first, last, scale;
      unsigned short * offsets;
      unsigned char * cache;
      int capacity, next;

      // After layout, the unused tail of the mark buffer is free until the
      // next rebuild. Cache only complete, resampled glyphs there. Long
      // formulas can use every mark and simply bypass this optimization.
      void reset_cache(mark * ops, int used) {
        static_assert(max_marks * sizeof(mark) <= 65535, "16-bit glyph offsets");
        capacity = int((max_marks - used) * sizeof(mark)) - int(face_size * sizeof(unsigned short));
        next = 1;
        if (capacity <= 0)
          return;
        offsets = (unsigned short *)(ops + used);
        memset(offsets, 0, face_size * sizeof(unsigned short));
        cache = (unsigned char *)(offsets + face_size);
      }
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
        int margin = first == content_top ? 8 : 0;
        int right = smaller(screen - margin, x + w), bottom = smaller(last, y + h);
        x = larger(margin, x);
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
        int weight = larger(1, scaled(1, scale));
        if (!dx || !dy) {
          rect(x + smaller(0, dx), y + smaller(0, dy), __builtin_abs(dx) + weight,
               __builtin_abs(dy) + weight, color);
          return;
        }
        int sx = dx < 0 ? -1 : 1, sy = dy < 0 ? -1 : 1, ax = __builtin_abs(dx),
            ay = __builtin_abs(dy), err = ax - ay;
        for (int n = larger(ax, ay); n >= 0; --n) {
          if (weight > 1)
            rect(x, y, weight, weight, color);
          else if (unsigned(x - 8) < available && y >= first && y < last)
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
      __attribute__((section(".mathpaint"), noinline)) void
      paint(const mark & m, int left, int axis, const unsigned short * palette) {
        int x = scaled(m.x, scale), y = scaled(m.y, scale);
        int dw = scaled(m.x + m.dx, scale) - x, dh = scaled(m.y + m.dy, scale) - y;
        x += left;
        y += axis;
        if (m.code < 0) {
          stroke(x, y, dw, dh, ink);
          return;
        }
        dw = larger(1, dw);
        dh = larger(1, dh);
        if (x >= screen - 8 || y >= last || x + dw <= 8 || y + dh <= first)
          return;
        const unsigned char * g = face_bitmap + face_offsets[m.code];
        int w = g[1], h = g[2];
        int start = larger(0, 8 - x), stop = smaller(dw, screen - 8 - x);
        unsigned char * save = 0;
        if (capacity > 0 && dw <= 255 && dh <= 255) {
          unsigned off = offsets[m.code];
          if (off && cache[off] == dw && cache[off + 1] == dh) {
            for (int j = larger(0, first - y); j < dh && y + j < last; ++j) {
              const unsigned char * src = cache + off + 2 + j * dw;
              unsigned short * p = vram + (y + j) * screen + x + start;
              for (int i = start; i < stop; ++i, ++p)
                if (src[i])
                  *p = palette[src[i]];
            }
            return;
          }
          if (!start && stop == dw && y >= first && y + dh <= last &&
              next + 2 + dw * dh <= capacity) {
            offsets[m.code] = next;
            cache[next++] = dw;
            cache[next++] = dh;
            save = cache + next;
            next += dw * dh;
          }
        }
        // Expand only this visible glyph. The scratch space is independent
        // of the zoom factor and never holds a scaled screen or formula.
        uint32_t decoded[glyph_bytes];
        const unsigned char * pixels = (const unsigned char *)decoded;
        int count = (w * h + 3) >> 2;
        if (count > glyph_bytes)
          return;
        const unsigned char * src = g + 4;
        for (int i = 0; i < count;) {
          unsigned mask = *src++;
          int end = smaller(count, i + 8);
          for (; i < end; ++i, mask >>= 1) {
            decoded[i] = mask & 1 ? math_pixels(*src++) : 0;
          }
        }
        int dx = w == dw ? 256 : (w << 8) / dw, dy = h == dh ? 256 : (h << 8) / dh;
        unsigned short source_x[glyph_width * max_scale / normal_scale];
        bool native = w == dw && h == dh;
        if (native && save)
          memcpy(save, pixels, w * h);
        if (!native) {
          if (w > glyph_width || dw > int(sizeof(source_x) / sizeof(*source_x)))
            return;
          for (int i = start; i < stop; ++i)
            source_x[i] = clamp(i * dx + dx / 2 - 128, (w - 1) << 8);
        }
        for (int j = larger(0, first - y); j < dh && y + j < last; ++j) {
          unsigned short * p = vram + (y + j) * screen + x + start;
          if (native) {
            for (int i = start; i < stop; ++i, ++p) {
              unsigned a = pixels[j * w + i];
              if (a)
                *p = palette[a];
            }
            continue;
          }
          // Interpolate vertically once per source column. The extra
          // sample duplicates the edge when the horizontal weight is zero.
          int sy = clamp(j * dy + dy / 2 - 128, (h - 1) << 8), v = sy & 255;
          const unsigned char * top_row = pixels + (sy >> 8) * w;
          const unsigned char * bottom_row = top_row + (v ? w : 0);
          unsigned short row[glyph_width + 1];
          for (int k = 0; k < w; ++k)
            row[k] = math_blend(top_row[k], bottom_row[k], v);
          row[w] = row[w - 1];
          for (int i = start; i < stop; ++i, ++p) {
            int sx = source_x[i], l = sx >> 8;
            int value = math_blend(row[l], row[l + 1], sx & 255);
            unsigned a = (value + 32768) >> 16;
            if (save)
              *save++ = a;
            if (a)
              *p = palette[a];
          }
        }
      }
    };

    struct formula {
      mark * ops;
      int used, depth, visited, fit_scale;
      bool failed;
      const context * ctx;

      formula(mark * buffer, GIAC_CONTEXT)
          : ops(buffer), used(0), depth(0), visited(0), fit_scale(0), failed(false),
            ctx(contextptr) {}
      void clear() {
        used = visited = fit_scale = 0;
        failed = false;
      }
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
        const unsigned char * g = face_bitmap + face_offsets[index];
        int factor = large ? normal_scale : 192;
        int rise = scaled(g[3] - 32, factor);
        int w = scaled(g[1], factor), h = scaled(g[2], factor);
        a.w = scaled(g[0], factor);
        if (g[1])
          push((a.w - w) / 2, -rise, index, w, h);
        a.end = used;
        a.up = larger(0, rise);
        a.down = larger(0, h - rise);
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
      // Sums and limits are centred. Integrals and evaluation brackets
      // use side scripts anchored to the top and bottom of the operator.
      box bounds(box symbol, const box & lo, const box & hi) {
        int w = larger(symbol.w, larger(lo.w, hi.w));
        move(symbol, (w - symbol.w) / 2, 0);
        move(lo, (w - lo.w) / 2, symbol.down + lo.up + 2);
        move(hi, (w - hi.w) / 2, -symbol.up - hi.down - 2);
        symbol.w = w;
        symbol.up += hi.up + hi.down + 2;
        symbol.down += lo.up + lo.down + 2;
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
      __attribute__((section(".mathpaint"))) box side_limits(box a, const box & lower,
                                                             const box & upper, bool integral) {
        // The lower hook of the display integral leans to the left.
        // Keep a small gap from the ink at each end independently.
        int xhi = a.w + (integral ? 1 : 3);
        int xlo = integral ? a.w / 2 + 1 : xhi;
        int ylo = larger(lower.up + 2, a.down - 1 + (lower.up - lower.down) / 2);
        int yhi = smaller(-upper.down - 2, -a.up + (upper.up - upper.down) / 2);
        move(lower, xlo, ylo);
        move(upper, xhi, yhi);
        a.up = upper.up - yhi;
        a.down = lower.down + ylo;
        a.w = larger(xlo + lower.w, xhi + upper.w);
        a.end = used;
        return a;
      }
      box evaluation(const gen & body, const gen & lo, const gen & hi, bool large) {
        box a = fence(layout(body, large), '[', large);
        box lower = layout(lo, false);
        box upper = layout(hi, false);
        return side_limits(a, lower, upper, false);
      }
      box expression(const gen & g, bool large, int precedence);
      box function(const gen & g, bool large, int precedence);
      box sequence(const vecteur & v, bool large);
      box matrix(const vecteur & v, bool large);
      box cases(const vecteur & v, bool large);
      box series(const vecteur & v, bool large, bool product);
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

    __attribute__((section(".mathpaint"), noinline)) box formula::sequence(const vecteur & v,
                                                                           bool large) {
      box a(used);
      for (unsigned i = 0; i < v.size() && !failed; ++i) {
        if (i)
          append(a, glyph(',' - 32, large), 1);
        append(a, layout(v[i], large), i ? 4 : 0);
        // Once a top-level prefix overflows, the rest cannot make it fit.
        // A smaller zoom remeasures the list before joining it again.
        if (depth == 1 && fit_scale && scaled(a.w, fit_scale) > available)
          break;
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

    bool trig_function(const unary_function_ptr & op) {
      return op == at_sin || op == at_cos || op == at_tan || op == at_cot || op == at_sec ||
             op == at_csc || op == at_sinh || op == at_cosh || op == at_tanh || op == at_sech ||
             op == at_csch || op == at_coth;
    }

    box formula::series(const vecteur & v, bool large, bool product) {
      if (v.empty())
        return stop();
      // A trailing reciprocal is the common representation of a quotient.
      // Keep the denominator intact, even when the numerator is a sum.
      unsigned count = v.size();
      bool divide = product && count >= 2 && v.back().is_symb_of_sommet(at_inv);
      if (divide)
        --count;
      box a(used);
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
              if (f.type == _VECT && f._VECTptr->size() == 2) {
                const gen & base = f._VECTptr->front();
                letter = base.type == _IDNT || half_power(f._VECTptr->back()) ||
                         (base.type == _SYMB && trig_function(base._SYMBptr->sommet));
              }
            }
            if (l.type == _SYMB && t.type == _SYMB && trig_function(l._SYMBptr->sommet) &&
                trig_function(t._SYMBptr->sommet))
              item.w = 3;
            else if (!numeric || !letter)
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
        append(a, item, a.w ? (product ? 1 : 3) : 0);
      }
      if (divide) {
        box b = layout(v.back()._SYMBptr->feuille, large);
        a = fraction_box(a, b);
      }
      return a;
    }

    __attribute__((section(".mathpaint"), noinline)) box
    formula::calculus(const unary_function_ptr & op, const vecteur & v, bool large) {
      if (op == at_derive) {
        // A trailing equality is an evaluation point, never an order.
        // Read it without evaluating the right side during G preview.
        bool short_point = v[1].is_symb_of_sommet(at_equal);
        const gen & binding = short_point ? v[1] : v.back();
        bool point = binding.is_symb_of_sommet(at_equal);
        bool order = v.size() == (point && !short_point ? 4u : 3u);
        const gen * x = &v[1];
        if (point) {
          const gen & eq = binding._SYMBptr->feuille;
          if (eq.type != _VECT || eq._VECTptr->size() != 2 || (short_point && v.size() > 3))
            return stop();
          if (short_point)
            x = &eq._VECTptr->front();
        }
        if (x->type != _IDNT || (order && (v[2].type != _INT_ || v[2].val <= 0)))
          return stop();
        box a = word("d", large);
        if (order)
          a = power(a, layout(v[2], false), large);
        box b = word("d", large);
        append(b, layout(*x, large, 5), 1);
        if (order)
          b = power(b, layout(v[2], false), large);
        a = fraction_box(a, b);
        append(a, fence(layout(v[0], large), '(', large), 2);
        if (point) {
          a.w += 4;
          line(a.w, -a.up, 0, a.up + a.down);
          box at = layout(binding, false);
          append(a, at, 4, larger(at.up + 2, a.down));
        }
        return a;
      }
      bool integral = op == at_integrate, limit = op == at_limit;
      box a = limit ? word("lim", large)
                    : glyph(integral       ? integral_glyph
                            : op == at_sum ? sum_glyph
                                           : product_glyph,
                            true);
      box lo(used), hi(used);
      if (v.size() >= 3) {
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
        if (!limit && v.size() == 4)
          hi = layout(v[3], false);
        a = integral ? side_limits(a, lo, hi, true) : bounds(a, lo, hi);
      }
      // Keep the integrand on a single horizontal axis. Wide integrals
      // pan left/right independently of the vertically separated terms.
      box body = layout(v[0], large, 3);
      append(a, body, 5, integral && body.up + body.down > 36 ? (body.up - body.down) / 2 : 0);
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
      int count = int(v.size() / 2) + 1, width = 0, test_width = 0, paired = 0, total = 0;
      for (int i = 0; i < count; ++i) {
        bool last = i + 1 == count;
        const gen & val = v[2 * i + (last ? 0 : 1)];
        rows[i] = val == undef ? word("undefined", false) : layout(val, large);
        tests[i] = word(last ? "otherwise" : "if", false);
        if (!last)
          append(tests[i], layout(v[2 * i], false), 5);
        width = larger(width, rows[i].w);
        test_width = larger(test_width, tests[i].w);
        paired = larger(paired, rows[i].w + tests[i].w);
        total += larger(rows[i].up, tests[i].up) + larger(rows[i].down, tests[i].down) + 7;
      }
      total -= 7;
      a.up = total / 2 + 2;
      a.down = total - a.up + 4;
      int y = -a.up + 2;
      // If the widest value and test occur on different rows, aligning
      // the tests on the right may fit the whole condition without panning.
      bool compact = width + 27 + test_width > available && paired + 27 <= available;
      for (int i = 0; i < count; ++i) {
        y += larger(rows[i].up, tests[i].up);
        move(rows[i], 15, y);
        int column = 27 + (compact ? paired - tests[i].w : width);
        move(tests[i], column, y);
        a.w = larger(a.w, column + tests[i].w);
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
        append(a, layout(arg, large, arg.is_symb_of_sommet(at_integrate) ? 0 : 3), 2);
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
        a = series(*args, large, mul);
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
            if (trig_function(fn)) {
              a = word(fn.ptr()->s, large);
              a = power(a, layout(right, false), large);
              const gen & u = left._SYMBptr->feuille;
              box argument = layout(u, large);
              if (u.type == _IDNT)
                append(a, argument, 4);
              else
                append(a, fence(argument, '(', large), 1);
              return precedence > 4 ? fence(a, '(', large) : a;
            }
          }
          a = layout(left, large, 5);
          a = power(a, layout(right, false), large);
          return precedence > 4 ? fence(a, '(', large) : a;
        }
        if (op == at_binary_minus) {
          // The product term in definite integration by parts is held
          // as subst(uv,x,b)-subst(uv,x,a). Never execute a substitution.
          if (left.is_symb_of_sommet(at_subst) && right.is_symb_of_sommet(at_subst)) {
            const gen &h = left._SYMBptr->feuille, &l = right._SYMBptr->feuille;
            if (h.type == _VECT && l.type == _VECT && h._VECTptr->size() == 3 &&
                l._VECTptr->size() == 3 && (*h._VECTptr)[1].type == _IDNT &&
                (*h._VECTptr)[1] == (*l._VECTptr)[1] && h._VECTptr->front() == l._VECTptr->front())
              return evaluation(h._VECTptr->front(), l._VECTptr->back(), h._VECTptr->back(), large);
          }
          a = layout(left, large, 2);
          box minus = sign('-', large);
          append(minus, layout(right, large, right.is_symb_of_sommet(at_integrate) ? 0 : 3), 3);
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
                      ? sequence(*right._VECTptr, large)
                      : layout(right, large);
          append(a, fence(b, op == at_at ? '[' : '(', large), 1);
          return a;
        }
      }
      // The input is not evaluated. Integral aliases therefore still carry
      // their original operator and do not yet have a list of result pages.
      bool integral =
          op == at_integrate || op == at_intsteps || (op == at_int && xcas_mode(ctx) != 3);
      if (op == at_intsteps && (!args || arg.subtype != _SEQ__VECT)) {
        a = calculus(*at_integrate, makevecteur(arg, vx_var), large);
        return precedence >= 3 ? fence(a, '(', large) : a;
      }
      if ((integral && (n == 2 || n == 4)) || ((op == at_sum || op == at_product) && n == 4) ||
          (op == at_limit && (n == 3 || n == 4)) ||
          (op == at_derive &&
           (n == 2 || n == 3 || (n == 4 && args->back().is_symb_of_sommet(at_equal))))) {
        if (op != at_derive && (*args)[1].type != _IDNT)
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
      box b = args && arg.subtype == _SEQ__VECT ? sequence(*args, large) : layout(arg, large);
      if (precedence <= 4 && arg.type == _IDNT && trig_function(op))
        append(a, b, 4);
      else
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
          append(a, sequence(v, large), 2);
          append(a, word("}", large), 2);
          return a;
        }
        return fence(sequence(v, large), g.subtype == _SEQ__VECT ? '(' : '[', large);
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

    const unsigned short black[] = {paper,  0xef9e, 0xdf1c, 0xce9b, 0xbe1a, 0xad76, 0x9d15, 0x8c94,
                                    0x7c12, 0x6b90, 0x634d, 0x52eb, 0x426a, 0x31e8, 0x2167, ink};
    box plain(formula & f, const gen & value, const char * source) {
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
          y += 28;
          continue;
        }
        if (ch < 32 || ch > 126)
          return f.stop();
        box t = f.glyph(ch - 32, true);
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
    // matching shape can also be user data and must keep its own structure.
    const gen * lesson_input(const gen & request, const gen & result) {
      const gen * call = &request;
      if (request.is_symb_of_sommet(at_sto)) {
        const gen & arg = request._SYMBptr->feuille;
        if (arg.type != _VECT || arg._VECTptr->size() != 2)
          return 0;
        call = &arg._VECTptr->front();
      }
      if (!call->is_symb_of_sommet(at_intsteps) || result.type != _VECT ||
          result.subtype != _LIST__VECT || result._VECTptr->size() < 2 ||
          result._VECTptr->size() > 99)
        return 0;
      return &call->_SYMBptr->feuille;
    }

    // Only independent top-level expressions can be browsed vertically.
    // Keep function arguments, matrix cells and an ordinary sum together.
    __attribute__((section(".mathpaint"), noinline)) const vecteur *
    expression_rows(const gen & g, bool labelled, bool solutions) {
      if (g.type == _VECT) {
        const vecteur & items = *g._VECTptr;
        if (labelled && items.size() == 1 && items.front().type == _VECT)
          return items.front()._VECTptr;
        if (items.size() < 2 || items.size() > 99)
          return 0;
        if (!labelled && !solutions && items.front().type == _VECT && ckmatrix(g))
          return 0;
        if (g.subtype == 0 || g.subtype == _SEQ__VECT || g.subtype == _LIST__VECT ||
            g.subtype == _SET__VECT || g.subtype == _VECTOR__VECT || solutions)
          return &items;
        return 0;
      }
      if (!g.is_symb_of_sommet(at_plus) && !g.is_symb_of_sommet(at_binary_minus))
        return 0;
      const gen & args = g._SYMBptr->feuille;
      if (args.type != _VECT || args._VECTptr->size() < 2 || args._VECTptr->size() > 32)
        return 0;
      const vecteur & v = *args._VECTptr;
      for (unsigned i = 0; i < v.size(); ++i) {
        const gen & t = v[i].is_symb_of_sommet(at_neg) ? v[i]._SYMBptr->feuille : v[i];
        if (!t.is_symb_of_sommet(at_integrate) && !t.is_symb_of_sommet(at_int) &&
            !(t.is_symb_of_sommet(at_limit) && has_op(t, *at_integrate)))
          return 0;
      }
      return &v;
    }

    // Fit the one- or two-digit numbers in the first native soft key.
    char * page_number(char * p, int n) {
      if (n >= 10)
        *p++ = '0' + n / 10;
      *p++ = '0' + n % 10;
      return p;
    }

    // Poll the physical soft keys only while zooming. A tap changes the
    // scale once. A hold repeats after a short delay, without blocking EXIT.
    __attribute__((section(".mathpaint"), noinline)) bool zoom_held(int key, int wait) {
      unsigned char state[12] = {};
      int code = key == KEY_CTRL_F5 ? KEY_PRGM_F5 : KEY_PRGM_F6;
      for (;;) {
        PRGM_GetKey_OS(state);
        if ((state[1] & 15) * 10 + (state[2] >> 4) != code)
          return false;
        if (!wait--)
          return true;
        OS_InnerWait_ms(20);
      }
    }

    bool present(formula & f, const gen * input, const gen & result, const gen * labels,
                 bool editable, const char * source, bool solutions) {
      const vecteur * lesson = input ? result._VECTptr : 0;
      const int pages = lesson ? int(lesson->size()) : 1;
      const vecteur * limits = lesson && pages >= 3 && input->type == _VECT &&
                                       input->subtype == _SEQ__VECT && input->_VECTptr->size() == 4
                                   ? input->_VECTptr
                                   : 0;
      const bool endpoints =
          limits && pages >= 4 && (*lesson)[pages - 2].is_symb_of_sommet(at_binary_minus);
      const int primitive = pages - (endpoints ? 3 : 2);
      if (limits && (is_inf((*limits)[2]) || is_inf((*limits)[3]) || is_inf(lesson->back()) ||
                     is_undef(lesson->back()) || lesson->back().is_symb_of_sommet(at_when) ||
                     has_op(result, *at_limit) || has_op((*lesson)[primitive], *at_integrate)))
        limits = 0;
      // Default to the same list layout as G. F1/F2 can still isolate a
      // particular step, including its evaluation brackets when applicable.
      bool focus = false;
      int term = 0;
      const vecteur * terms = 0;
      int page = 0, row = 0, x = 0, y = 0, repeat = 0, delay = 0;
      const vecteur * rows = 0;
      int joined_width = 0, step_width = 0;
      bool raw = false, fallback = false, rebuild = true;
      char menu[48];
      box layout;
      surface s = {(unsigned short *)GetVRAMAddress(), top, LCD_HEIGHT_PX, normal_scale};
      if (!s.vram)
        return false;
      // Preview the literal list as it appears in the input line. Parsing it
      // once, without eval, preserves the same grouping as pressing G on the
      // printed result (notably for fractions and nested products). Keep the
      // original object for the editor, clipboard, last and step annotations.
      gen preview;
      const gen * shown = &result;
      if (!source && !labels && result.type == _VECT && result.subtype == _LIST__VECT &&
          taille(result, 256) < 256 &&
          (lesson || has_op(result, *at_integrate) || has_op(result, *at_limit))) {
        const string text = result.print(f.ctx);
        if (text.size() < GEN_PRINT_BUFSIZE) {
          const gen parsed = parsed_gen(f.ctx);
          preview = gen(text, f.ctx);
          parsed_gen(parsed, f.ctx);
          if (preview.type == _VECT && preview.subtype == _LIST__VECT &&
              preview._VECTptr->size() == result._VECTptr->size())
            shown = &preview;
        }
      }
      for (;;) {
        const gen & item = focus ? (*lesson)[page] : result;
        if (rebuild) {
          fallback = false;
          f.clear();
          const gen & whole = labels ? *labels : focus ? item : *shown;
          bool bracket = focus && limits &&
                         (page == primitive || (endpoints && page < primitive &&
                                                item.is_symb_of_sommet(at_binary_minus)));
          terms = 0;
          step_width = 0;
          // Reuse the joined width when changing rows. Crossing the width
          // threshold when zooming switches the navigation axes.
          if (!joined_width || !rows) {
            rows = raw ? 0 : expression_rows(whole, labels, solutions);
            if (rows && whole.type == _VECT)
              f.fit_scale = s.scale;
            layout = raw       ? plain(f, item, source)
                     : bracket ? f.evaluation(whole, (*limits)[2], (*limits)[3], true)
                               : f.layout(whole, true);
            joined_width = rows ? (f.failed ? max_coord : layout.w) : 0;
            if (scaled(joined_width, s.scale) <= available) {
              rows = 0;
              row = term = 0;
            }
          }
          if (rows) {
            f.clear();
            const gen & part = (*rows)[row];
            if (whole.type == _VECT && part.type == _SYMB) {
              // A single step may contain several complete integrals. Keep
              // their operators while allowing the integrands to pan intact.
              terms = expression_rows(part, false, false);
              if (terms) {
                layout = f.layout(part, true);
                step_width = f.failed ? max_coord : layout.w;
                if (scaled(step_width, s.scale) <= available)
                  terms = 0;
                f.clear();
              }
            }
            if (!terms)
              term = 0;
            else if (term < 0)
              term = int(terms->size()) - 1;
            const gen & parent = terms ? part : whole;
            const gen & entry = terms ? (*terms)[term] : part;
            bool subtract = parent.is_symb_of_sommet(at_binary_minus);
            if (parent.type == _SYMB && (terms ? term : row) &&
                (subtract || !entry.is_symb_of_sommet(at_neg))) {
              layout = f.sign(subtract ? '-' : '+', true);
              box operand = f.layout(entry, true);
              if (subtract && entry.is_symb_of_sommet(at_neg))
                operand = f.fence(operand, '(', true);
              f.append(layout, operand, 4);
            } else
              layout = bracket ? f.evaluation(entry, (*limits)[2], (*limits)[3], true)
                               : f.layout(entry, true);
          }
          if (f.failed && !raw && (lesson || source)) {
            rows = terms = 0;
            joined_width = row = term = 0;
            f.clear();
            layout = plain(f, item, source);
            fallback = true;
          }
          if (f.failed || !layout.w)
            return false;
          s.reset_cache(f.ops, f.used);
          // Native Cas50 PrintMini draws all six soft keys. The page index
          // shares the previous-page key, leaving the full canvas for math.
          if (lesson && !focus)
            page = row;
          strcpy(menu, pages > 1 ? "<      | Next |" : " Auto  | Copy |");
          if (pages > 1 || rows) {
            if (pages == 1)
              memset(menu, ' ', 7);
            char * p = pages > 1 ? page_number(menu + 2, page + 1) : page_number(menu + 1, row + 1);
            *p++ = '/';
            page_number(p, pages > 1 ? pages : int(rows->size()));
          }
          strcat(menu, editable ? " Edit  |" : "       |");
          strcat(menu, (raw || fallback) ? " Math |" : " Text |");
          strcat(menu, " Size-|Size+");
          x = y = 0;
          rebuild = false;
        }
        int width = scaled(layout.w, s.scale);
        int h = scaled(layout.up + layout.down, s.scale);
        x = clamp(x, width - available);
        y = clamp(y, h - height);
        s.band(top, LCD_HEIGHT_PX - top, paper);
        s.first = content_top;
        s.last = content_bottom;
        int left = 8 + larger(0, (available - width) / 2) - x;
        int axis = content_top + scaled(layout.up, s.scale) + larger(0, (height - h) / 2) - y;
        for (int i = 0; i < layout.end; ++i)
          s.paint(f.ops[i], left, axis, black);
        s.first = top;
        s.last = LCD_HEIGHT_PX;
        scrollbar(s, x, width, available, false);
        int stride = larger(h, height);
        int position = row * stride + y;
        int span = rows ? int(rows->size()) * stride : h;
        if (terms) {
          const int count = int(terms->size());
          position = row * stride + (term * stride + y) / count;
          span += height - (height + count - 1) / count;
        }
        scrollbar(s, position, span, height, true);
        int key = 0;
        casiostatus(0, 0, 0, 0);
        if (repeat && zoom_held(repeat, 0)) {
          casiostatus(menu, menu, menu, equation_menu_bg);
          DisplayStatusArea();
          Bdisp_PutDisp_DD();
          if (zoom_held(repeat, delay))
            key = repeat;
        }
        // A held G key repeats while the input preview is already visible.
        delay = key ? 2 : 11;
        repeat = 0;
        if (!key) {
          do {
            if (in_ckgetkey(&key, 1, menu, menu, menu, equation_menu_bg) < 0)
              return true;
          } while (source && key == KEY_CHAR_FRAC);
        }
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
          joined_width = row = term = 0;
          rebuild = true;
        }
        bool out = key == KEY_CTRL_F5 || key == KEY_CHAR_MINUS;
        if (out || key == KEY_CTRL_F6 || key == KEY_CHAR_PLUS) {
          const int zoom =
              larger(min_scale, smaller(max_scale, s.scale + (out ? -zoom_step : zoom_step)));
          if (zoom != s.scale) {
            // When already panned, keep the centre of the viewport in place.
            if (x)
              x = (x + available / 2) * zoom / s.scale - available / 2;
            if (y)
              y = (y + height / 2) * zoom / s.scale - height / 2;
            s.scale = zoom;
            s.reset_cache(f.ops, f.used);
            if (joined_width && (scaled(joined_width, zoom) > available) != bool(rows)) {
              joined_width = 0;
              rebuild = true;
            } else if (step_width && (scaled(step_width, zoom) > available) != bool(terms)) {
              rebuild = true;
            }
            if (key == KEY_CTRL_F5 || key == KEY_CTRL_F6)
              repeat = key;
          }
        }
        if ((pages == 1 && key == KEY_CTRL_F1) || key == '0') {
          s.scale = normal_scale;
          focus = false;
          joined_width = row = term = 0;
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
          x = width;
        if (key == KEY_CTRL_UP) {
          if (terms && !y && term) {
            --term;
            rebuild = true;
          } else if (rows && !y && row) {
            --row;
            term = -1;
            rebuild = true;
          } else
            y -= 36;
        }
        if (key == KEY_CTRL_DOWN) {
          if (terms && y + height >= h && term + 1 < int(terms->size())) {
            ++term;
            rebuild = true;
          } else if (rows && y + height >= h && row + 1 < int(rows->size())) {
            ++row;
            term = 0;
            rebuild = true;
          } else
            y += 36;
        }
        if (pages > 1) {
          int next = page;
          if (key == KEY_CTRL_F1 || key == KEY_CTRL_PAGEUP)
            next = (page + pages - 1) % pages;
          if (key == KEY_CTRL_F2 || key == KEY_CTRL_PAGEDOWN)
            next = (page + 1) % pages;
          if (next != page) {
            focus = true;
            page = next;
            joined_width = row = term = 0;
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
    const gen * input = source ? 0 : lesson_input(request, result);
    if (!editable && !source && !input)
      return false;
    mark * items = (mark *)malloc(max_marks * sizeof(mark));
    if (!items)
      return false;
    formula f(items, contextptr);
    bool handled =
        present(f, input, result, labels, editable, source, request.is_symb_of_sommet(at_solve));
    free(items);
    return handled;
  }
} // namespace giac
