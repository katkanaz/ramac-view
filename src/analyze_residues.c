/*!
* @file analyze_residues.c
* @author Kateřina Nazarčuková (505827)
* @date 16. 6. 2024
* @brief Load residues and calculate their dihedral angles
*/

#include <stdio.h>
#include <string.h>
#include <math.h>

#include "analyze_residues.h"

#define PI 3.141592


RESIDUE_TYPE residue_types[RESD_TYPES_COUNT] = 
{
  {"UNK", 'X', 153/255.0, 153/255.0, 153/255.0},
  {"ALA", 'A', 204/255.0, 255/255.0, 255/255.0},
  {"ARG", 'R', 230/255.0,   6/255.0,   6/255.0},
  {"ASN", 'N', 255/255.0, 153/255.0,   0/255.0},
  {"ASP", 'D', 255/255.0, 204/255.0, 153/255.0},
  {"CYS", 'C',   0/255.0, 255/255.0, 255/255.0},
  {"GLN", 'Q', 255/255.0, 102/255.0,   0/255.0},
  {"GLU", 'E', 255/255.0, 204/255.0,   0/255.0},
  {"GLY", 'G',   0/255.0, 255/255.0,   0/255.0},
  {"HIS", 'H', 255/255.0, 255/255.0, 153/255.0},
  {"ILE", 'I',   0/255.0,   0/255.0, 128/255.0},
  {"LEU", 'L',  51/255.0, 102/255.0, 255/255.0},
  {"LYS", 'K', 198/255.0,   6/255.0,   0/255.0},
  {"MET", 'M', 153/255.0, 204/255.0, 255/255.0},
  {"PHE", 'F',   0/255.0, 204/255.0, 255/255.0},
  {"PRO", 'P', 255/255.0, 255/255.0,   0/255.0},
  {"SER", 'S', 204/255.0, 255/255.0, 153/255.0},
  {"THR", 'T',   0/255.0, 255/255.0, 153/255.0},
  {"TRP", 'W', 204/255.0, 153/255.0, 255/255.0},
  {"TYR", 'Y', 204/255.0, 255/255.0, 204/255.0},
  {"VAL", 'V',   0/255.0,   0/255.0, 255/255.0}
};



ATOM atoms[MAX_ATOMS] = {0};
int count_atoms = 0; // Number of atoms in the pdb file
RESIDUE residues[RES_SIZE] = {0};
int count_residues = 0; // Number of residues in the pdb file

typedef struct {
    double x;
    double y;
    double z;
} VECTOR_3D;


/**
 * @brief Load all residues into the residues array
 * 
 * @return int 1 if there was an arror, 0 otherwise
 */
int load_residues() {
    int residue = -1;
    int index_count = -1;

    for (int i = 0; i < count_atoms; i++) {
        if (residue != atoms[i].res_num) { // Found new residue
            if (count_residues >= RES_SIZE) {
                printf("Input error: Exceeded maximun number of residues\n");
                return 1;
            }
            count_residues++;
            index_count++;
            if (residue != -1) { // If not first residue
                residues[index_count-1].last_atom = i-1;
            }
            residues[index_count].res_num = atoms[i].res_num;
            strncpy(residues[index_count].res_name, atoms[i].res_name, 3);
            residues[index_count].res_name[3] = '\0';
            for (int j = 0; j < RESD_TYPES_COUNT; j++) {
                if (strncmp(residues[index_count].res_name, residue_types[j].code3, 4) == 0) {
                    residues[index_count].residue_type = j;
                }
            }
            residues[index_count].first_atom = i;
            residue = atoms[i].res_num;
        }
    }
    if (residue != -1) {
        residues[index_count].last_atom = count_atoms-1;
    }
    return 0;
}


/**
 * @brief Find atoms of each residue that make up the peptide backbone and save their atoms array index
 */
void find_peptide_backbone() {
    int res_idx = -1;
    int residue = -1;

    for (int i = 0; i < count_atoms; i++) {
        if (residue != atoms[i].res_num) { // Found new residue
            residue = atoms[i].res_num;
            res_idx += 1;
        }
        if (strncmp(atoms[i].atom_name, " N  ", 4) == 0) {
            residues[res_idx].atom_n = i;  
        }
        else if (strncmp(atoms[i].atom_name, " CA ", 4) == 0) {
            residues[res_idx].atom_c_alpha = i;
        }
        else if (strncmp(atoms[i].atom_name, " C  ", 4) == 0) {
            residues[res_idx].atom_c = i;
        }
        else if (strncmp(atoms[i].atom_name, " O  ", 4) == 0) {
            residues[res_idx].atom_o = i;
        }
    }
}


/**
 * @brief Calculate scalar product of two 3D vectors
 * 
 * @param a 3D vector a
 * @param b 3D vector b
 * @return double Scalar product of a and b
 */
double scalar_product(VECTOR_3D a, VECTOR_3D b) {
    return (a.x * b.x) + (a.y * b.y) + (a.z * b.z);
}


/**
 * @brief Calculate cross product of two 3D vectors
 * 
 * @param a 3D vector a
 * @param b 3D vector b
 * @return VECTOR_3D Cross product of a and b
 */
VECTOR_3D cross_product(VECTOR_3D a, VECTOR_3D b) {
    VECTOR_3D v = {
        .x = (a.y * b.z) - (a.z * b.y),
        .y = (a.z * b.x) - (a.x * b.z),
        .z = (a.x * b.y) - (a.y * b.x)
    };

    return v;
}


/**
 * @brief Calculate dihedral angle between 4 given atoms
 * 
 * Can be used to calculate dihedral angle for a protein residue i:
 *   To obtain the angle phi: C(i-1) – N(i) – CA(i) - C(i)
 *   To obtain the angle psi: N(i) – CA(i) – C(i) - N(i+1)
 * 
 * @param atom_1_idx Index of atom 1 in atoms array
 * @param atom_2_idx Index of atom 2 in atoms array
 * @param atom_3_idx Index of atom 3 in atoms array
 * @param atom_4_idx Index of atom 4 in atoms array
 * @return double Dihedral angle in degrees
 */
double calc_dihedral_angle(int atom_1_idx, int atom_2_idx, int atom_3_idx, int atom_4_idx) {
    double b2_len = 0.0;
    double deg_angle = 0.0;
    double rad_angle = 0.0;

    VECTOR_3D b1 = {
        .x = atoms[atom_2_idx].x - atoms[atom_1_idx].x,
        .y = atoms[atom_2_idx].y - atoms[atom_1_idx].y,
        .z = atoms[atom_2_idx].z - atoms[atom_1_idx].z,
    };

    VECTOR_3D b2 = {
        .x = atoms[atom_3_idx].x - atoms[atom_2_idx].x,
        .y = atoms[atom_3_idx].y - atoms[atom_2_idx].y,
        .z = atoms[atom_3_idx].z - atoms[atom_2_idx].z,
    };

    VECTOR_3D b3 = {
        .x = atoms[atom_4_idx].x - atoms[atom_3_idx].x,
        .y = atoms[atom_4_idx].y - atoms[atom_3_idx].y,
        .z = atoms[atom_4_idx].z - atoms[atom_3_idx].z,
    };

    b2_len = sqrt((b2.x * b2.x) + (b2.y * b2.y) + (b2.z * b2.z));

    VECTOR_3D b1_modified = {
        .x = b1.x * b2_len,
        .y = b1.y * b2_len,
        .z = b1.z * b2_len,
    };

    rad_angle = atan2(scalar_product(b1_modified, cross_product(b2, b3)), scalar_product(cross_product(b1, b2), cross_product(b2, b3)));

    deg_angle = rad_angle * (180.0 / PI);

    return deg_angle;
}


/**
 * @brief Calculate dihedral angles for all residues in residues array
 * 
 * Dihedral angles are not defined for the fist and last residue
 */
void calc_res_dihedral_angles() {
    for (int i = 1; i < (count_residues - 1); i++) { // dihedral angle undefined for first and last residue
        residues[i].angle_phi = calc_dihedral_angle(residues[i-1].atom_c, residues[i].atom_n, residues[i].atom_c_alpha, residues[i].atom_c);
        residues[i].angle_psi = calc_dihedral_angle(residues[i].atom_n, residues[i].atom_c_alpha, residues[i].atom_c, residues[i+1].atom_n);
    }
}
