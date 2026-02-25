

#define positive_part(A) ((A) > 0.0 ? (A) : 0.0)
#define min(A, B) ((A) < (B) ? (A) : (B))
#define max(A, B) ((A) < (B) ? (B) : (A))
#define INFINITE_TIME 1000000000000000000.0 // A time instant we will hopefully never reach
#define N_OUTPUTS 100
#define TOL 1e-10 // Para controlar Newton

// Some system constants
#define c_0 1.1
#define r_cr 1.004
#define r_cr_tumour 0
// #define aminus 216591.00 //327458.1053764686 ////329051.1801055567/////  //8.5 HORAS EN SEGUNDOS //8250 era el valor primitivo (uds. desconocidas)
// #define aminus_m 130000
#define typical_oxy 1 // Valor tipico de la concentracion del oxigeno, INVENTADO
// Medido en moles por metro

#define beta_oxy 0.2
#define beta_oxy_tumour 0
#define severe_hypoxia 0.01 // 1% del valor tipico

// Some functions determining division rates
#define c_cr(x) (1.0 - 0.4 * log((0.51 + (1.0 - 1.0 / (1.0 - 0.45185 / (x * x))) / 2.0) / 0.0085))
// #define DAMAGE_FRACTION 0.7

// parameters for therapy regime

#define DAY_SEC 86400
// #define DAY_SEC 1
#define HOUR_SEC 3600
// #define HOUR_SEC 62.5
// #define THERAPY_INTERVAL (7 * DAY_SEC)  // therapy every 2 days
// #define THERAPY_DURATION (8 * HOUR_SEC) // 4 hours session of threapy
#define N_LENGTHSCALES 17.0
#define N_CYCLES 5000
#define N_SUB_CYCLES 500.0
#define N_SUB_L 10.0

#define POPULATION_N 0
#define POPULATION_M 1
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_linalg.h>
#include <gsl/gsl_blas.h>

////////////////****************************////////////////////////////////

// STRUCTS

struct sim_parameters
{
    // --- GLOBAL PARAMETERS ---
    double delta_x; // spatial step (dimensional)
    double delta_t; // time step (dimensional)
    long n_xslots;  // number of spatial slots
    long initial_slots;
    double CFL_number; // stability control (dimensionless)
    double Delta_x_hat;
    double Delta_t_hat;
    double tStop; 
    long n_files; 

    // --- OXYGEN PARAMETERS ---
    double k_decay;           // dimensional decay rate
    double k_consumption;     // dimensional consumption rate
    double source_oxygen;     // source term
    double diff_coef_oxygen;  // oxygen diffusion coefficient
    double diff_coefs_oxygen_hat;  // Doxygen / Dpopulation
    double k_decay_hat;       // dimensionless decay
    double k_consumption_hat; // dimensionless consumption
    double source_oxygen_hat; // dimensionless source
    double p6_over_p3;        // ratio of model parameters
    double critical_oxy;      // critical oxygen (dimensional)
    double critical_oxy_hat;  // critical oxygen (dimensionless)
    double c_eq; 

    // --- FLUX PARAMETERS ---
    long flux_to_m;          // 0 = no flux, 1 = flux from N to M
    double damaged_fraction; // fraction of cells that become damaged

    // --- THERAPY PARAMETERS ---
    double therapy_interval;  // in days
    double therapy_duration;  // in hours
    double survival_fraction; // survival fraction during therapy
    double therapy_dose;      // survival rate
    double survival_rate;     // to compute equations inside functions

    // --- DERIVED OR SECONDARY VALUES ---
    double typical_lengthscale; // typical spatial scale
    double n_eq;

    char simulation_type; // e.g., "therapy-induced damage"
    double aplus;         // deprecated

    double n_cycles; 
    double n_sub_cycles; 
    double diffusion_ratio; 
    double epsilon; 
    double n_lengthscales; 
    double n_sub_l; 

    int number_of_populations; 
};

struct population_params
{
    double diff_coef;
    double death_rate;
    double a_minus;
    double tau_p;

    double diff_coef_pop_hat; // diff_coef_hat
    double death_rate_hat;
    double a_minus_hat;

    double n_eq; 
    double c_eq; 
};
// SUBROUTINES

///////////////////
// READ FILE

long Read_Init_Space(
    FILE *DATA_FILE,
    double **pinitial_population);
long Read_Init_Space_tumour(
    FILE *DATA_FILE,
    double **pinitial_population);

long Read_Init_Space_Oxygen(
    FILE *DATA_FILE,
    double **pinitial_oxygen);

void Read_params_population(struct population_params *pop, FILE *file);

void Read_params_sim(struct sim_parameters *params,
                     FILE *SIM_DATA);

///////////////////////
// PDE SOLVER FILE

// WE always include a survival fraction (take =1 for no therapy regimes)
void EvalPopulation(struct sim_parameters *params, struct population_params *pop, 
                    double *kpop, // rhs readout
                    double *density_previous,
                    double *threshold);

void EvalOxygen(struct sim_parameters *params,
                double *koxy,                 // rhs readout
                double *oxygen_concentration, // old status oxygen
                double *density_of_individuals);

void Eulerpop_oxy(struct sim_parameters *params,
                  double delta_t,
                  double *density_of_individuals,
                  double *division_threshold,
                  double *oxygen_concentration);

void GlobalPDE_Handler(
    struct sim_parameters *params,
    double *density_of_individuals,
    double *division_threshold,
    double *oxygen_concentration);

//////////////////////
// UTILITIES FILE

void reverse(char s[]);

void itoa(int n,
          char s[]);

void Print_Vector(
    FILE *OUTPUT_DATA,
    char *output_path,
    int iteration, // Si ponemos char no podemos pasar de 127 ficheros
    long vector_size,
    double *vector);

void Print_VectorLocation(
    FILE *OUTPUT_DATA,
    char *output_path,
    char iteration,
    long vector_size,
    double *vector);

double Get_Eigenvalue(
    double *division_threshold,
    long xslot,
    double death_rate,
    double tau_p,
    double survival_rate);

double GetMax(
    double *number_of_cells,
    long n_xslot);

void Compute_division_threshold(struct sim_parameters *params,
    struct population_params *pop,
                                double *division_threshold,   // array encoding that info vs spatial location
                                double *oxygen_concentration, // current oxygen concentration vs space
                                long right_boundary);

void Compute_equilibria(struct sim_parameters *sim, struct population_params *pop, 
                        double pneq,
                        double pceq);

void tridiag_neumann0(double alpha, double b, double gamma,
                      double *n_cells, int size, gsl_vector *lower,
                      gsl_vector *main, gsl_vector *upper);

void cn_neumann0(gsl_matrix *A, int size);

void create_diagonal_matrix(gsl_matrix *A, double *diagonal_values, int size);

void EvalOxy_CN(struct sim_parameters *params, double dt,
                double *density_of_individuals, double *density_of_damaged,
                double *oxygen_concentration,
                double alpha, double b, double gamma);


void GlobalPDE_Handler_Implicit(struct sim_parameters *params, struct population_params *pop1,
                                struct population_params *pop2, 
                                double *density_of_individuals, double *density_of_damaged,
                                double *division_threshold, double *division_threshold_m,
                                double *oxygen_concentration, double *lambda_pop1, double *lambda_pop2);

// void GlobalPDE_Handler_Implicit_tumour(
//     struct sim_parameters_tumour *params,
//     double *density_of_individuals,
//     double *division_threshold,
//     double *oxygen_concentration, double *lambda);
int Is_in_therapy(double t, gsl_matrix *therapy_intervals);

void Rescale_parameters(struct sim_parameters *p, struct population_params *pop, double ccr);

void EvalDamagedPop_Euler(struct sim_parameters *params, 
    struct population_params *pop,
       struct population_params *pop2, double dt,
                          double *density_of_individuals,
                          double *damaged_cells,
                          double *division_threshold,
                          double *division_threshold_m,
                          double *lambda, double *lambda_m, double *lambda_max,
                          double alpha, double b, double gamma, double d, double *oxygen_concentration);
void tridiag_neumann_damaged(double alpha, double b, double gamma, double d, double *n_cells, double *killed_to_damaged, int size, gsl_vector *lower, gsl_vector *main, gsl_vector *upper);

gsl_matrix *Therapy_Intervals(double t_total, double t_therapy, double t_interval);
void Write_Debug_Info(FILE *MESSAGES,
                      const char *exe_name,
                      const char *init_pop_file,
                      const char *init_oxy_file,
                      const char *pars_pop1_file,
                      const char *pars_pop2_file,
                      const char *pars_sim_file,
                      struct sim_parameters *sim,
                      struct population_params *pop1,
                      struct population_params *pop2);

                      void Initialize_population_gaussian(double *density_population_1,
                                     int n_xslots);
                                     void Initialize_oxygen_smooth(double *oxygen,
                              double *density_population_1,
                              int n_xslots,
                              double S,
                              double k1,
                              double k2);
                              double Get_Eigenvalue_ArcTan(double oxygen,  struct sim_parameters *simulation,
    struct population_params *pop);
    void EvalPop_CN2(struct sim_parameters *sim,
                struct population_params *pop,
                double dt,
                double *density_of_individuals,
                double *division_threshold, double *lambda,
                double alpha, double b, double gamma, double *oxygen_concentration); 