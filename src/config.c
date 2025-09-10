/*!
* @file config.c
* @author Kateřina Nazarčuková (505827)
* @date 16. 6. 2024
* @brief Load configuration file
*/

#include <stdio.h>
#include <string.h>

#include "config.h"

#define BUF_SIZE 1000

/**
 * Load configuration file
 * 
 * @param config_file Path of the configuration file
 * @param[out] config Pointer to config
 * @returns 1 if there was an error, 0 otherwise
*/
int load_config_file(char config_file[], CONFIG *config) {
    char buf[BUF_SIZE] = "";
    char s_left[50] = "";
    char s_right[50] = "";
    FILE *f = NULL;
    f = fopen(config_file, "r");
    if (f == NULL) {
        printf("Configuration file can't be opened\n");
        return 1;
    }

    while (feof(f) == 0) {
        memset(buf, '\0', BUF_SIZE); 
        if (fgets(buf, BUF_SIZE, f) == NULL) {
            break;
        }

        if (buf[0] == '#') {
            continue;
        }
        sscanf(buf, " %[^= ] %*[= ] %[^\n]", s_left, s_right);

        if (strncmp(s_left, "INPUT_FILE", 10) == 0) {
            strncpy(config->input_file, s_right, 50);
        }
        else if (strncmp(s_left, "WINDOW_SIZE", 11) == 0) {
            sscanf(s_right, " %d , %d", &config->win_width, &config->win_height);
        } 
    }

    if (strlen(config->input_file) <= 0) {
        printf("Config error: input file path is required\n");
        return 1;
    }

    if (config->win_width == 0 && config->win_height == 0) {
        printf("Config error: Window width and height is required. Minimum supported size is 450x450\n");
        return 1;
    }
    if (config->win_width < 450 || config->win_height < 450) {
        printf("Config error: Minimum supported window size is 450x450\n");
        return 1;
    }
    
    fclose(f);
    f = NULL;

    return 0;
}
