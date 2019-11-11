    struct args_s
    {
      char    *path;
      char    *out_path;
      double   timestep;
      double   max_time;
      double   reduce_potential;
      uint64_t frameskip;
      uint8_t  numerical;
      uint64_t copies;
      double   temperature;
      double   pressure;
      double   density;
    };

    struct universe_s
    {
      FILE     *output_file;
      FILE     *input_file;
      uint64_t  iterations;
      char     *meta_name;
      char     *meta_author;
      char     *meta_comment;
      uint64_t  ref_atom_nb;
      uint64_t  ref_bond_nb;
      atom_t   *ref_atom;
      atom_t   *atom;
      uint64_t  copy_nb;
      uint64_t  atom_nb;
      double    size;
      double    time;
      double    temperature;
      double    pressure;
    };

    struct atom_s
    {
      uint8_t   element;
      uint8_t   bond_nb;
      uint64_t *bond;
      double   *bond_strength;
      double    charge;
      double    epsilon;
      double    sigma;
      vec3d_t   pos;
      vec3d_t   vel;
      vec3d_t   acc;
      vec3d_t   frc;
    };

    struct vec3d_s
    {
      double x;
      double y;
      double z;
    };

    args_t            *args_init                   (args_t *args);
    args_t            *args_check                  (args_t *args);
    args_t            *args_parse                  (args_t *args, int argc, char **argv);
    universe_t        *force_bond                  (vec3d_t *frc, universe_t *universe, const size_t a1, const size_t a2);
    universe_t        *force_electrostatic         (vec3d_t *frc, universe_t *universe, const size_t a1, const size_t a2);
    universe_t        *force_lennardjones          (vec3d_t *frc, universe_t *universe, const size_t a1, const size_t a2);
    universe_t        *force_angle                 (vec3d_t *frc, universe_t *universe, const size_t a1, const size_t a2);
    universe_t        *force_total                 (vec3d_t *frc, universe_t *universe, const size_t atom_id);
    extern char const *model_symbol                (uint8_t atom);
    extern double      model_mass                  (uint8_t atom);
    extern double      model_covalent_radius       (uint8_t atom);
    extern double      model_vdw_radius            (uint8_t atom);
    extern double      model_bond_angle            (uint8_t atom);
    universe_t        *potential_bond              (double *pot, universe_t *universe, const size_t a1, const size_t a2);
    universe_t        *potential_electrostatic     (double *pot, universe_t *universe, const size_t a1, const size_t a2);
    universe_t        *potential_lennardjones      (double *pot, universe_t *universe, const size_t a1, const size_t a2);
    universe_t        *potential_angle             (double *pot, universe_t *universe, const size_t a1, const size_t a2);
    universe_t        *potential_total             (double *pot, universe_t *universe, const size_t atom_id);
    universe_t        *universe_init               (universe_t *universe, const args_t *args);
    void               universe_clean              (universe_t *universe);
    universe_t        *universe_populate           (universe_t *universe);
    universe_t        *universe_setvelocity        (universe_t *universe);
    universe_t        *universe_load               (universe_t *universe, char *input_file_buffer);
    universe_t        *universe_printstate         (universe_t *universe);
    int                universe_simulate           (universe_t *universe, const args_t *args);
    universe_t        *universe_iterate            (universe_t *universe, const args_t *args);
    universe_t        *universe_energy_kinetic     (universe_t *universe, double *energy);
    universe_t        *universe_energy_potential   (universe_t *universe, double *energy);
    universe_t        *universe_energy_total       (universe_t *universe, double *energy);
    universe_t        *universe_reducepot          (universe_t *universe, args_t *args);
    universe_t        *universe_reducepot_coarse   (universe_t *universe);
    universe_t        *universe_reducepot_fine     (universe_t *universe);
    universe_t        *universe_parameters_print   (universe_t *universe, const args_t *args);
    void               atom_init                   (atom_t *atom);
    void               atom_clean                  (atom_t *atom);
    int                atom_is_bonded              (universe_t *universe, const uint8_t a1, const uint8_t a2);
    universe_t        *atom_update_frc_numerical   (universe_t *universe, const uint64_t atom_id);
    universe_t        *atom_update_frc_analytical  (universe_t *universe, const uint64_t atom_id);
    universe_t        *atom_update_acc             (universe_t *universe, const uint64_t atom_id);
    universe_t        *atom_update_vel             (universe_t *universe, const args_t *args, const uint64_t atom_id);
    universe_t        *atom_update_pos             (universe_t *universe, const args_t *args, uint64_t atom_id);
    universe_t        *atom_enforce_pbc            (universe_t *universe, const uint64_t atom_id);
    vec3d_t           *vec3d_add                   (vec3d_t *dest, const vec3d_t *v1, const vec3d_t *v2);
    vec3d_t           *vec3d_sub                   (vec3d_t *dest, const vec3d_t *v1, const vec3d_t *v2);
    vec3d_t           *vec3d_mul                   (vec3d_t *dest, const vec3d_t *v, const double lambda);
    vec3d_t           *vec3d_div                   (vec3d_t *dest, const vec3d_t *v, const double lambda);
    vec3d_t           *vec3d_cross                 (vec3d_t *dest, const vec3d_t *v1, const vec3d_t *v2);
    vec3d_t           *vec3d_unit                  (vec3d_t *dest, const vec3d_t *v);
    double             vec3d_dot                   (const vec3d_t *v1, const vec3d_t *v2);
    double             vec3d_mag                   (const vec3d_t *v);
    vec3d_t           *vec3d_marsaglia             (vec3d_t *v);
    void              *retstr                      (void *ret, const char *str, const char *file, const int line);
    int                retstri                     (const int ret, const char *str, const char *file, const int line);
    double             retstrf                     (const double ret, const char *str, const char *file, const int line);
    uint64_t           line_nb                     (const char *str);