#ifndef KHICAS_RASTER_LINE_H
#define KHICAS_RASTER_LINE_H

// Shared by console graphics and the CAS drawing commands. Keep the steps
// in full-width signed registers: SH GCC 7.3 can zero-extend signed char -1
// to 255. Count major-axis pixels so each line has a finite work bound.
template <void (*pixel)(int, int, unsigned short)>
static void raster_line(int x, int y, int end_x, int end_y, int style) {
  if (x < -4095 || x > 4095 || y < -4095 || y > 4095 || end_x < -4095 || end_x > 4095 ||
      end_y < -4095 || end_y > 4095)
    return;
  static const unsigned short masks[] = {0xffff, 0xff00, 0xf0f0, 0xcccc,
                                         0xaaaa, 0xfff0, 0xf000, 0xc0c0};
  const int width = 1 + ((style >> 16) & 7);
  const unsigned mask = masks[(style >> 22) & 7];
  const unsigned short color = style;
  const int ix = end_x > x ? 1 : -1, iy = end_y > y ? 1 : -1;
  const int dx = (end_x - x) * ix, dy = (end_y - y) * iy;
  const bool horizontal = dx >= dy;
  const int major = horizontal ? dx : dy, minor = horizontal ? dy : dx;
  const int step = horizontal ? ix : iy;
  int error = 2 * minor - major;
  pixel(x, y, color);
  for (int i = 1; i <= major; ++i) {
    if (error > 0 || (error == 0 && step > 0)) {
      if (horizontal)
        y += iy;
      else
        x += ix;
      error -= 2 * major;
    }
    if (horizontal)
      x += ix;
    else
      y += iy;
    error += 2 * minor;
    if (mask & (1u << (i & 15))) {
      for (int shift = -width / 2; shift < (width + 1) / 2; ++shift)
        pixel(horizontal ? x : x + shift, horizontal ? y + shift : y, color);
    }
  }
}
#endif
