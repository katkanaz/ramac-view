/*!
* @file analyze_residues.h
* @author Kateřina Nazarčuková (505827)
* @date 16. 6. 2024
* @brief Load residues and calculate their dihedral angles
*/

#ifndef _H_ANALYZE_RESIDUES
#define _H_ANALYZE_RESIDUES

#define MAX_ATOMS 2500
#define RES_SIZE 2000
#define RESD_TYPES_COUNT 21

typedef struct {
    char log_name[7];
    int atom_num;
    char atom_name[5];
    char alt_position;
    char res_name[4];
    char chain_id;
    int res_num;
    char insert_residue;
    double x;
    double y;
    double z;
    double occupancy;
    double temperature_factor;
    char comp_name[3];
    char charge[3];
} ATOM;

extern ATOM atoms[MAX_ATOMS];
extern int count_atoms; // Number of atoms in the pdb file

typedef struct {
    int first_atom;
    int last_atom;
    int res_num;
    char res_name[4];
    int residue_type;
    int atom_c;
    int atom_c_alpha;
    int atom_n;
    int atom_o;
    double angle_phi;
    double angle_psi;  
} RESIDUE;

extern RESIDUE residues[RES_SIZE];
extern int count_residues; // Number of residues in the pdb file

typedef struct {
    char code3[4];  // Three-letter code
    char code1;     // One-letter code
    double color_r;
    double color_g;
    double color_b;
} RESIDUE_TYPE;

extern RESIDUE_TYPE residue_types[RESD_TYPES_COUNT];

int load_residues();
void find_peptide_backbone();
void calc_res_dihedral_angles();

#endif
