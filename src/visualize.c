/*!
* @file visualize.c
* @author Kateřina Nazarčuková (505827)
* @date 16. 6. 2024
* @brief Create Ramachandran plot
*/

#include <stdio.h>
#include <string.h>

#include <g2.h>
#include <g2_X11.h>

#include "visualize.h"
#include "analyze_residues.h"

#define BUF_SIZE 256 // General string buffer size

typedef struct {
    double r;
    double g;
    double b;
} COLOR;

typedef struct {
    int x;
    int y;
} POINT_2D;


/**
 * @brief Convert (phi, psi) angles to global window coordinates
 * 
 * @param phi Phi angle, corresponds to x axis
 * @param psi Psi angle, corresponds to y axis
 * @param plot_width Width of the plot area
 * @param plot_height Height of the plot area
 * @param x_off Plot area offset on the x axis from window origin
 * @param y_off Plot area offset on the y axis from window origin
 * @return POINT_2D Global window coordinates
 */
POINT_2D angle_to_coord(double phi, double psi, double plot_width, double plot_height, int x_off, int y_off) {
    POINT_2D p = {
        .x = (plot_width * ((phi + 180) / 360)) + x_off,
        .y = (plot_height * ((psi + 180) / 360)) + y_off,
    };
    return p;
}


/**
 * @brief Scatter plot all residues
 * 
 * @param win g2 device ID
 * @param plot_width Width of the plot area
 * @param plot_height Height of the plot area
 * @param x_off Plot area offset on the x axis from window origin
 * @param y_off Plot area offset on the y axis from window origin
 */
void plot_data(int win, double plot_width, double plot_height, int x_off, int y_off) {
    int black = 1;
    int radius = 5;

    for (int i = 1; i < count_residues - 1; i++) {
        POINT_2D center = angle_to_coord(residues[i].angle_phi, residues[i].angle_psi, plot_width, plot_height, x_off, y_off);

        g2_set_line_width(win, 0);
        g2_pen(win, g2_ink(win, residue_types[residues[i].residue_type].color_r,
                                residue_types[residues[i].residue_type].color_g,
                                residue_types[residues[i].residue_type].color_b));
        g2_filled_rectangle(win, center.x - radius, center.y - radius, center.x + radius, center.y + radius);

        g2_set_line_width(win, 1);
        g2_pen(win, black);
        g2_rectangle(win, center.x - radius, center.y - radius, center.x + radius, center.y + radius);
    }
}


/**
 * @brief Create a single legend item
 * 
 * @param win g2 device ID
 * @param text Text to display
 * @param color Legend color
 * @param block_width Colored block width
 * @param x Bottom left x coordinate
 * @param y Bottom left y coordinate
 */
void legend_item(int win, char *text, COLOR color, int block_width, int x, int y) {
    int block_height = 12;
    int spacing = 10;

    g2_set_line_width(win, block_height);
    g2_pen(win, g2_ink(win, color.r, color.g, color.b));
    g2_line(win, x, y + (double)block_height / 2, x + block_width, y + (double)block_height / 2);

    int black = 1;
    g2_pen(win, black);
    g2_string(win, x + block_width + spacing, y, text);
}


/**
 * @brief Create Ramachandran plot for residues in residues array
 * 
 * @param config Config information
 */
void make_plot(CONFIG config) {
    int win = 0;
    int black = 1;

    int left_axis = 60;
    int top_axis = 60;
    int bottom_axis = 120;
    int tick_len = 5;
    int legend_width = 110;

    double plot_width = config.win_width - left_axis - legend_width;
    double plot_height = config.win_height - top_axis - bottom_axis;

    int tick_label_top_margin = 20;
    int tick_label_right_margin = 35;
    int tick_label_h_offset = 3;
    int tick_label_v_offset = 7;

    char buf[BUF_SIZE] = "";

    win = g2_open_X11(config.win_width, config.win_height);

    // Plot name
    g2_set_font_size(win, 15);
    g2_string(win, 40, config.win_height - 30, "Ramachandran plot");

    // Make plot
    g2_set_line_width(win, 1);
    g2_pen(win, black);
    // Left axis
    g2_line(win, left_axis, bottom_axis - tick_len, left_axis, config.win_height - top_axis);
    // Botom axis
    g2_line(win, left_axis - tick_len, bottom_axis, config.win_width - legend_width, bottom_axis);
    // Right axis
    g2_line(win, config.win_width - legend_width, bottom_axis - tick_len, config.win_width - legend_width, config.win_height - top_axis);
    // Top axis
    g2_line(win, left_axis - tick_len , config.win_height - top_axis, config.win_width - legend_width, config.win_height - top_axis);
    // Middle horizontal
    g2_line(win, left_axis - tick_len, bottom_axis + (plot_height / 2), config.win_width - legend_width, bottom_axis + (plot_height / 2));
    // Middle vertical
    g2_line(win, (plot_width / 2) + left_axis, bottom_axis - tick_len, (plot_width / 2) + left_axis, config.win_height - top_axis);

    // Horizontal ticks
    g2_line(win, (plot_width / 4) + left_axis, bottom_axis - tick_len, (plot_width / 4) + left_axis, bottom_axis);
    g2_line(win, ((plot_width / 4) * 3) + left_axis, bottom_axis - tick_len, ((plot_width / 4) * 3) + left_axis, bottom_axis);
    // Vertical ticks
    g2_line(win, left_axis - tick_len, bottom_axis + (plot_height / 4), left_axis, bottom_axis + (plot_height / 4));
    g2_line(win, left_axis - tick_len, bottom_axis + ((plot_height / 4) * 3), left_axis, bottom_axis + ((plot_height / 4) * 3));

    // Horizontal tick labels
    for (int i = 0; i < 5; i++) {
        sprintf(buf, "%d", -180 + (i * 90));
        int len = strlen(buf);
        g2_string(win, left_axis + (plot_width * i/4) - (tick_label_h_offset * len), bottom_axis - tick_label_top_margin, buf);
    }
    g2_string(win, left_axis + (plot_width * 2/4) - (tick_label_h_offset * 3), bottom_axis - 35, "phi");

    // Vertical tick labels
    for (int i = 0; i < 5; i++) {
        sprintf(buf, "%d", -180 + (i * 90));
        int len = 4 - strlen(buf);
        g2_string(win, left_axis - tick_label_right_margin + (tick_label_v_offset * len), bottom_axis + (plot_height * i/4) - 5, buf);
    }
    g2_string(win, left_axis - 65 + (tick_label_v_offset * 3), bottom_axis + (plot_height * 2/4) - 5, "psi");
    
    // Make legend
    COLOR alpha_helix_col = {246/255.0, 187/255.0, 186/255.0};
    COLOR beta_sheet_col = {174/255.0, 233/255.0, 252/255.0};
    legend_item(win, "Alpha helixes", alpha_helix_col, 45, left_axis, 60);
    legend_item(win, "Beta sheets", beta_sheet_col, 45, left_axis + 150, 60);

    for (int i = 0; i < 21; i++) {
        legend_item(win, residue_types[i].code3, (COLOR){residue_types[i].color_r, residue_types[i].color_g, residue_types[i].color_b},
                    20, config.win_width - legend_width + 20, config.win_height - top_axis - 5 - (i * 15));
    }

    // Secondary structure areas
    g2_set_line_width(win, 0);
    g2_pen(win, g2_ink(win, alpha_helix_col.r, alpha_helix_col.g, alpha_helix_col.b));
    POINT_2D bottom_left_a = angle_to_coord(-110, -80, plot_width, plot_height, left_axis, bottom_axis);
    POINT_2D top_right_a = angle_to_coord(-40, -20, plot_width, plot_height, left_axis, bottom_axis);
    g2_filled_rectangle(win, bottom_left_a.x, bottom_left_a.y, top_right_a.x, top_right_a.y);

    g2_pen(win, g2_ink(win, beta_sheet_col.r, beta_sheet_col.g, beta_sheet_col.b));
    POINT_2D bottom_left_b = angle_to_coord(-150, 90, plot_width, plot_height, left_axis, bottom_axis);
    POINT_2D top_right_b = angle_to_coord(-50, 170, plot_width, plot_height, left_axis, bottom_axis);
    g2_filled_rectangle(win, bottom_left_b.x, bottom_left_b.y, top_right_b.x, top_right_b.y);
   
    // Plot residue data
    plot_data(win, plot_width, plot_height, left_axis, bottom_axis);

    // File name
    g2_pen(win, black);
    sprintf(buf, "PDB file: %s", config.input_file);
    g2_set_font_size(win, 15);
    g2_string(win, 40, 20, buf);

    // For the program to not close
    getchar();
    g2_close(win);
}
