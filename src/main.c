/*!
* @file main.c
* @author Kateřina Nazarčuková (505827)
* @date 16. 6. 2024
* @brief Read PDB file and display Ramachandran plot
* @note Configuration file must contain the following options, each on separate lines:
*         "INPUT_FILE = path_to_pdb_file"
*         "WINDOW_SIZE = width, height"
*       The minimum supported window size si 450x450
*/

#include <stdio.h>
#include <string.h>

#include "analyze_residues.h"
#include "visualize.h"
#include "config.h"

#define BUF_SIZE 1000


/**
 * @brief Read PDB file into array atoms
 * 
 * @param input_pdb_file Name of PDB file to read
 * @return int 1 if there was an arror, 0 otherwise
 */
int read_pdb_file(char input_pdb_file[]) {
    char buf[BUF_SIZE] = "";
    char s[30] = "";
    FILE *f = NULL;

    f = fopen(input_pdb_file, "r");
    if (f == NULL) {
        perror("Input file error");
        return 1;
    }
    
    while (feof(f) == 0) {
        if (count_atoms >= MAX_ATOMS) {
            printf("Input error: Exceeded maximun number of atoms\n");
            return 1;
        }
        memset(buf, '\0', BUF_SIZE); 
        if (fgets(buf, BUF_SIZE, f) == NULL) {
            break;
        }
        if (strncmp(buf, "ATOM", 4) == 0) {
            strncpy(atoms[count_atoms].log_name, buf, 6);
            atoms[count_atoms].log_name[6] = '\0';

            strncpy(s, buf+6, 5);
            s[5] = '\0';
            sscanf(s, "%d", &atoms[count_atoms].atom_num);

            strncpy(atoms[count_atoms].atom_name, buf+12, 4); 
            atoms[count_atoms].atom_name[4] = '\0'; 

            atoms[count_atoms].alt_position = buf[16];

            strncpy(atoms[count_atoms].res_name, buf+17, 3);
            atoms[count_atoms].res_name[3] = '\0';

            atoms[count_atoms].chain_id = buf[21];

            strncpy(s, buf+22, 4);
            s[4] = '\0';
            sscanf(s, "%d", &atoms[count_atoms].res_num);

            atoms[count_atoms].insert_residue = buf[26];

            strncpy(s, buf+30, 8);
            s[8] = '\0';
            sscanf(s, "%lf", &atoms[count_atoms].x);

            strncpy(s, buf+38, 8);
            s[8] = '\0';
            sscanf(s, "%lf", &atoms[count_atoms].y);

            strncpy(s, buf+46, 8);
            s[8] = '\0';
            sscanf(s, "%lf", &atoms[count_atoms].z);

            strncpy(s, buf+54, 6);
            s[6] = '\0';
            sscanf(s, "%lf", &atoms[count_atoms].occupancy);

            strncpy(s, buf+60, 6);
            s[6] = '\0';
            sscanf(s, "%lf", &atoms[count_atoms].temperature_factor);

            strncpy(atoms[count_atoms].comp_name, buf+76, 2);
            atoms[count_atoms].comp_name[2] = '\0';

            strncpy(atoms[count_atoms].charge, buf+78, 2);
            atoms[count_atoms].charge[2] = '\0';

            count_atoms++;
        }
    }

    fclose(f);
    f = NULL;

    return 0;
}


int main(int argc, char *argv[]) {
    if (argc < 2) {
        printf("Not enough arguments\n");
        return 1;
    }

    char *config_file = argv[1];

    CONFIG config = {0};
    if (load_config_file(config_file, &config) == 1) {
        return 1;
    }

    if (read_pdb_file(config.input_file) == 1) {
        return 1;
    }

    if (load_residues() == 1) {
        return 1;
    }
    
    find_peptide_backbone();
    calc_res_dihedral_angles();
    make_plot(config);

    return 0;
}
