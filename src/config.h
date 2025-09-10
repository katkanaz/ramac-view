/*!
* @file config.h
* @author Kateřina Nazarčuková (505827)
* @date 16. 6. 2024
* @brief Load configuration file
*/

#ifndef _H_CONFIG
#define _H_CONFIG

#define INPUT_FILE_SIZE 100

typedef struct {
    char input_file[INPUT_FILE_SIZE];
    int win_width;
    int win_height;
} CONFIG;

int load_config_file(char config_file[], CONFIG *config);

#endif
