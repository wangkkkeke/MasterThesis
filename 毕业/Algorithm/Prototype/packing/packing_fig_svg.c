#include <stdio.h>

#include "proto_api.h"
#include "packing_fig.h"

/*
 * Fixed layout so G4-1..G4-4 figures can sit side-by-side.
 * Plot region is square; physical axes use one common scale (equal aspect).
 */
int packing_write_fig_svg(const char *path, const char *title,
                          double xmin, double xmax, double ymin, double ymax,
                          double radius_m, unsigned seed)
{
    FILE *fp;
    int i;
    const double canvas_w = 520.0;
    const double canvas_h = 560.0;
    const double margin_x = 50.0;
    const double title_y = 28.0;
    const double meta0_y = 48.0;
    const double meta1_y = 64.0;
    const double plot_top = 84.0;
    const double plot_size = 400.0; /* square viewport */
    const double footer_y = 530.0;
    double Lx, Ly, Lmax, scale;
    double plot_w, plot_h, ox, oy;
    double px, py, pr;
    double R_mm;

    if (path == 0 || title == 0 || !(xmax > xmin) || !(ymax > ymin)) {
        return -1;
    }

    fp = fopen(path, "w");
    if (!fp) {
        return -1;
    }

    Lx = xmax - xmin;
    Ly = ymax - ymin;
    Lmax = (Lx > Ly) ? Lx : Ly;
    scale = plot_size / Lmax;
    plot_w = Lx * scale;
    plot_h = Ly * scale;
    ox = margin_x + 0.5 * (plot_size - plot_w);
    oy = plot_top + 0.5 * (plot_size - plot_h);
    R_mm = radius_m * 1000.0;
    /* glyph radius in px: proportional to R, capped for visibility */
    pr = radius_m * scale;
    if (pr < 2.5) {
        pr = 2.5;
    }
    if (pr > 8.0) {
        pr = 8.0;
    }

    fprintf(fp, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n");
    fprintf(fp,
            "<svg xmlns=\"http://www.w3.org/2000/svg\" "
            "width=\"%.0f\" height=\"%.0f\" viewBox=\"0 0 %.0f %.0f\">\n",
            canvas_w, canvas_h, canvas_w, canvas_h);
    fprintf(fp, "<rect width=\"100%%\" height=\"100%%\" fill=\"#f7f7f5\"/>\n");

    fprintf(fp,
            "<text x=\"%.1f\" y=\"%.1f\" font-family=\"Georgia, serif\" "
            "font-size=\"18\" fill=\"#111\">%s</text>\n",
            margin_x, title_y, title);
    fprintf(fp,
            "<text x=\"%.1f\" y=\"%.1f\" font-family=\"Georgia, serif\" "
            "font-size=\"13\" fill=\"#222\">N = %d</text>\n",
            margin_x, meta0_y, sphere_num);
    fprintf(fp,
            "<text x=\"%.1f\" y=\"%.1f\" font-family=\"Georgia, serif\" "
            "font-size=\"13\" fill=\"#222\">R = %.3g mm</text>\n",
            margin_x + 110.0, meta0_y, R_mm);
    fprintf(fp,
            "<text x=\"%.1f\" y=\"%.1f\" font-family=\"Georgia, serif\" "
            "font-size=\"13\" fill=\"#222\">Seed = %u</text>\n",
            margin_x, meta1_y, seed);

    /* square outer guide (equal canvas slot) + actual domain box */
    fprintf(fp,
            "<rect x=\"%.1f\" y=\"%.1f\" width=\"%.1f\" height=\"%.1f\" "
            "fill=\"#ffffff\" stroke=\"#cccccc\" stroke-width=\"1\"/>\n",
            margin_x, plot_top, plot_size, plot_size);
    fprintf(fp,
            "<rect x=\"%.1f\" y=\"%.1f\" width=\"%.1f\" height=\"%.1f\" "
            "fill=\"none\" stroke=\"#222222\" stroke-width=\"1.5\"/>\n",
            ox, oy, plot_w, plot_h);

    for (i = 0; i < sphere_num; ++i) {
        px = ox + (sphere_x[i] - xmin) * scale;
        py = oy + (ymax - sphere_y[i]) * scale;
        fprintf(fp,
                "<circle cx=\"%.2f\" cy=\"%.2f\" r=\"%.2f\" "
                "fill=\"#1a5f7a\" fill-opacity=\"0.85\" "
                "stroke=\"#0d3a4a\" stroke-width=\"0.5\"/>\n",
                px, py, pr);
    }

    fprintf(fp,
            "<text x=\"%.1f\" y=\"%.1f\" font-family=\"Georgia, serif\" "
            "font-size=\"11\" fill=\"#555\">"
            "XY projection  |  equal aspect  |  plot %.0f×%.0f px</text>\n",
            margin_x, footer_y, plot_size, plot_size);
    fprintf(fp, "</svg>\n");
    fclose(fp);
    return 0;
}

