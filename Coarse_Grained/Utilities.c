

#include "Header.h"

// SUBROUTINES

// Reverses a string
// This is an example in Kernigan-Ritchie's book
void reverse(char s[])
{

    int c, i, j;

    for (i = 0, j = strlen(s) - 1; i < j; i++, j--)
    {
        c = s[i];
        s[i] = s[j];
        s[j] = c;
    };
}; // end reverse

// Converts an integer n into a string of characters s
// This is an example in Kernigan-Ritchie's book
void itoa(int n,
          char s[])
{

    int i, sign;

    if ((sign = n) < 0)
    {
        n = -n;
    };
    i = 0;

    do
    {
        s[i++] = n % 10 + '0';
    } while ((n /= 10) > 0);

    if (sign < 0)
    {
        s[i++] = '-';
    };
    s[i] = '\0';
    reverse(s);

}; // end itoa

// Data output handling
void Print_Vector(
    FILE *OUTPUT_DATA, // where to print the stuff
    char *output_path, // where is that file located
    int iteration,     // current iteration of the method
    long vector_size,
    double *vector)
{

    char extension[5] = ".txt";
    char tag[7] = "";
    long slot;

    itoa(iteration, tag);
    strcat(output_path, tag);
    strcat(output_path, extension);

    if ((OUTPUT_DATA = fopen(output_path, "w")) == NULL)
    {
        fprintf(stderr, "Error: output file could not be opened\n");
        exit(1);
    };
    // print the stuff:
    for (slot = 0; slot < vector_size - 1; slot++)
    {
        fprintf(OUTPUT_DATA, "%.10lf\n", vector[slot]);
    };
    fprintf(OUTPUT_DATA, "%.10lf", vector[slot]);

    // close the file
    fclose(OUTPUT_DATA);

}; // end Print_Vector

// Same as before but oncluding abcissae
void Print_VectorLocation(
    FILE *OUTPUT_DATA, // where to print the stuff
    char *output_path, // where is that file located
    char iteration,    // current iteration of the method
    long vector_size,
    double *vector)
{

    char extension[5] = ".txt";
    char tag[7] = "";
    long slot;

    itoa(iteration, tag);
    strcat(output_path, tag);
    strcat(output_path, extension);

    if ((OUTPUT_DATA = fopen(output_path, "w")) == NULL)
    {
        fprintf(stderr, "Error: output file could not be opened\n");
        exit(1);
    };
    // print the stuff:
    for (slot = 0; slot < vector_size; slot++)
    {
        fprintf(OUTPUT_DATA, "%ld %lf\n", slot, vector[slot]);
    };
    // close the file
    fclose(OUTPUT_DATA);

}; // end Print_VectorLocation

// Computing the coarse-grained proliferation rate lambda
// Including a survival rate (see eq. 48 de la Cruez et al 2016)
// We removed tau_p since we perform with adimensional units (see implementation notes)
double Get_Eigenvalue(
    double *threshold,
    long xslot,
    double death_rate,
    double tau_p, // deprecated
    double survival_rate

)
{

    double aux = 0.0;
    double eigenvalue = 0.0;
    int i = 0;

    // Newton's procedure

    if (threshold[xslot] >= INFINITE_TIME)
    {
        eigenvalue = -death_rate;
    }
    // if(threshold[xslot]>=INFINITE_TIME){eigenvalue=0.0018;}
    else
    {
        do
        {
            eigenvalue = aux;

            aux = eigenvalue - (eigenvalue + death_rate + 1) * (threshold[xslot] * (eigenvalue + death_rate) + log(1 + eigenvalue + death_rate) - log(2 * survival_rate)) / (1 + threshold[xslot] * (eigenvalue + death_rate + 1));

            i++;
        } while ((fabs(aux - eigenvalue) > TOL) && (i < 7));
        eigenvalue = aux;

    }; // end if-else

    return (eigenvalue);

}; // end Get_Eigenvalue
double Get_Eigenvalue_ArcTan(double oxygen,  struct sim_parameters *simulation,
    struct population_params *pop){
    // Get eigenvalue for a specific amount of oxygen (not for all the array)
    double c_crit;
    double death_rate; 


    death_rate = (pop->death_rate);
    c_crit = (simulation->critical_oxy_hat)*(simulation->c_eq);

    return death_rate * atan((oxygen - 1.7*c_crit) / c_crit);



}
// Specific routine to get the highest value in a given array
// Useful for those cases in which we do not loop through age structure
double GetMax(double *number_of_cells, long n_xslot)
{

    double temp_store = 0;
    long x_slot;

    for (x_slot = 0; x_slot < n_xslot; x_slot++)
    {
        if (number_of_cells[x_slot] > temp_store)
        {
            temp_store = number_of_cells[x_slot];
        };
    };

    return (temp_store);

}; // end GetMax

// Stuff to compute division thresholds depending on the spatial location
void Compute_division_threshold(
    struct sim_parameters *simulation,
    struct population_params *pop,
    double *division_threshold,   // array encoding that info vs spatial location
    double *oxygen_concentration, // current oxygen concentration vs space
    long right_boundary)
{

    long x_slot;
    struct sim_parameters *p;
    double p6_over_p3;
    double c_crit;
    double aminus_hat;

    p6_over_p3 = (simulation->p6_over_p3);
    c_crit = (simulation->critical_oxy_hat)*(simulation->c_eq);
   
 
    
    aminus_hat = (pop->a_minus);

    if (p6_over_p3 > r_cr)
    {
        for (x_slot = 0; x_slot <= right_boundary; x_slot++)
        {
            // division_threshold[x_slot]=aplus*exp(-oxygen_concentration[x_slot]/cecero)/Delta_t;
            fprintf(stderr, "Vuelva usted manana\n");
        };
    }
    else
    {

        for (x_slot = 0; x_slot <= right_boundary; x_slot++)
        {
            if (oxygen_concentration[x_slot] <= c_crit)
            {
                division_threshold[x_slot] = INFINITE_TIME;
            }
            else
            {

                // division_threshold[x_slot] = aminus_hat*(pow(1+exp(7.5*(oxygen_concentration[x_slot]-c_crit)), -1));
                division_threshold[x_slot] = aminus_hat * pow(oxygen_concentration[x_slot] / c_crit - 1, -beta_oxy);
                if (division_threshold[x_slot] == 0.000)
                {
                    printf("Division threshold is  %lf", division_threshold[x_slot]);
                    printf("oxygen %lf, slot %ld", oxygen_concentration[x_slot], x_slot); 
                }
            };
        };
    };
};

// NOTES: 1) as it stands, cells do not freeze when they enter quiescence
// PERO ESTO YA ESTA CONFIRMADO CON TOMAS

// ORIGINAL
// void Compute_equilibria(struct sim_parameters *params,
//                         double *pneq,
//                         double *pceq
//                         ){
//         struct sim_parameters *p;
//         double k_decay;
//         double k_consumption;
//         double source_oxygen;
//         double survival_rate;
//         double death_rate; //death rates
//         double tau_p;
//         double p6_over_p3;
//         double ccritico;

//         p= (struct sim_parameters *) params;
//         k_decay=(p->k_decay_hat);
//         k_consumption=(p->k_consumption_hat);
//         source_oxygen=(p->source_oxygen_hat);
//         survival_rate=(p->survival_rate);
//         death_rate=(p->death_rate_hat);
//         tau_p=(p->tau_p);
//         p6_over_p3=(p->p6_over_p3);
//                             printf("survival rate inside compute equilibria %lf \n", survival_rate);
//         ccritico=(typical_oxy*severe_hypoxia)*(c_cr(p6_over_p3)/c_cr(1));
//                             printf("c critico inside compute equilibria %lf \n", ccritico);
//                             printf("survival rate inside compute equilibria %lf \n", survival_rate);

//                             printf("tau_p inside compute equilibria %lf \n", tau_p);
//                             printf("death_rate inside compute equilibria %lf \n", death_rate);
//                             printf("aminus inside compute equilibria %lf \n", aminus);
//                             printf("beta oxy inside compute equilibria %lf \n", beta_oxy);

//         *pceq=ccritico*(1+pow(
//                         log(2*survival_rate/(1+death_rate*tau_p))/(death_rate*aminus),
//                         -1/beta_oxy));
//                             printf("c equilibrio inside compute equilibria %lf \n", *pceq);

//         *pneq=(source_oxygen-k_decay*(*pceq))/(k_consumption*(*pceq));
//                             printf("n_equilibria inside compute equilibria %lf \n", *pneq);

// };//end compute equilibria
void Compute_equilibria(struct sim_parameters *sim, struct population_params *pop,
                        double pneq,
                        double pceq)
{
       double k_decay = sim->k_decay;
    double k_consumption = sim->k_consumption;
    double source_oxygen = sim->source_oxygen;
    double survival_rate = sim->survival_rate;
    double death_rate = pop->death_rate;
    double tau_p = pop->tau_p;
    double p6_over_p3 = sim->p6_over_p3;
    double a_minus = pop->a_minus;

    // printf("survival rate inside compute_equilibria: %lf\n", survival_rate);

    double ccritico = typical_oxy * severe_hypoxia * (c_cr(p6_over_p3) / c_cr(1));
    // printf("c critico inside compute_equilibria: %lf\n", ccritico);

    double inside_log = 2 * survival_rate / (1 + death_rate * tau_p);
    if (inside_log <= 0)
    {
        fprintf(stderr, "Error: log argument <= 0 in Compute_equilibria\n");
        pceq = -1;
        pneq = -1;
        return;
    }

    pceq = ccritico * (1 + pow(log(inside_log) / (death_rate * a_minus), -1 / beta_oxy));
    printf("c equilibrio inside compute_equilibria: %lf\n", pceq);

    if (pceq == 0 || k_consumption == 0)
    {
        printf("oxy eq %lf \n", pceq);
        printf("k_consumption %lf \n", k_consumption);

        fprintf(stderr, "Error: division by zero in Compute_equilibria\n");
        pneq = -1;
        return;
    }
    pneq = (source_oxygen - k_decay * (pceq)) / (k_consumption * (pceq));
    // printf("pneq %lf \n", pneq);
    // // pceq = 1.0;
    // // pneq = 1.0;
    printf("n_equilibria inside compute_equilibria: %lf\n", pneq);
    printf("c equilibrio inside compute_equilibria: %lf\n", pceq);

}

// Function to check if time t is in any therapy interval
int Is_in_therapy(double t, gsl_matrix *therapy_intervals)
{
    size_t n = therapy_intervals->size1;

    for (size_t i = 0; i < n; i++)
    {
        double inicio = gsl_matrix_get(therapy_intervals, i, 0);
        double fin = gsl_matrix_get(therapy_intervals, i, 1);

        if (t >= inicio && t <= fin)
            return 1; // Sí está en terapia
    }
    return 0; // No está en terapia
}

void Rescale_parameters(struct sim_parameters *sim, struct population_params *pop, double ccr)
{
    pop->n_eq = sim->k_decay/ sim->k_consumption; 
    
    sim->c_eq = sim->source_oxygen/ sim->k_decay; 
    pop->death_rate_hat = pop->death_rate * pop->tau_p;
   
    // p->aminus_hat = p->a_minus/ p->tau_p;
    pop->a_minus_hat = pop->a_minus / pop->tau_p;
    // sim->diff_coefs_ratio = sim->diff_coef_oxygen / pop->diff_coef; //ESTO HABRIA QUE CAMBIARLO 
    // sim->k_decay_hat = sim->k_decay * pop->tau_p; //ESTO HABRIA QUE CAMBIARLO 
    // sim->k_consumption_hat = sim->k_consumption * pop->tau_p * pop->n_eq;  //ESTO HABRIA QUE CAMBIARLO 
    // sim->source_oxygen_hat = sim->source_oxygen * pop->tau_p / sim->c_eq; //ESTO HABRIA QUE CAMBIARLO 

    // sim->typical_lengthscale = sqrt(pop->diff_coef * pop->tau_p); // old adimensionalisation 
    sim->typical_lengthscale = sqrt(sim->diff_coef_oxygen * pop->tau_p); // new adimensionalisation (juan)

    sim->diff_coefs_oxygen_hat =(sim->diff_coef_oxygen * pop->tau_p)/ ((sim->typical_lengthscale )*(sim->typical_lengthscale )); 
    
    // sim->diff_coefs_oxygen_hat  = sim->diff_coef_oxygen / pop->diff_coef; 
    sim->k_decay_hat = sim->k_decay * pop->tau_p; 
    sim->k_consumption_hat = sim->k_decay  * pop->tau_p;  // K2 IS K DECAY !!!!!
    sim->source_oxygen_hat = sim->k_decay  * pop->tau_p ;
    // sim->typical_lengthscale = sqrt(pop->diff_coef * pop->tau_p); // our l 


    // THE LENGTHSCALE IS THE WIDTH OF THE TRAVELLING FRONT 
    sim->critical_oxy_hat = ccr / sim->c_eq;

    // sim->Delta_x_hat = sim->delta_x / sim->typical_lengthscale;
    sim->Delta_x_hat = N_LENGTHSCALES/(sim->n_xslots); 
    //  sim->Delta_x_hat = sim->delta_x / sim->typical_lengthscale;
    // sim->Delta_x_hat =  1.0 /N_SUB_L; 

    printf("delta x hat %lf\n", sim->Delta_x_hat); 
    printf("n lengthscales %f\n", N_LENGTHSCALES); 
    printf("n x slots %ld\n", sim->n_xslots); 
    
    // sim->total_length = N_LENGTHSCALES * sim->typical_lengthscale; // en unidades fisicas (SI)
    // sim->total_length_hat = N_LENGTHSCALES;  // LONGITUD DEL INTERVALO EN UNIDADES INTERNAS 
    // sim->total_time = N_CYCLES * pop->tau_p; 
    // sim->total_time_hat = N_CYCLES 
    // sim->Delta_t_hat = sim->delta_t / pop->tau_p; // OLD!!!
    sim->Delta_t_hat = 1 / N_SUB_CYCLES; // el numero de pasos en los que quiero dividir cada ciclo celular. Cambiar segun el metodo numerico. 
    // double ratioDcDn = sim->diff_coef_oxygen / pop->diff_coef;   // D_c / D_n
    // double CFL = 0.5;  // accuracy, not stability
    // sim->Delta_t_hat = CFL * sim->Delta_x_hat * sim->Delta_x_hat
    //                 / fmax(1.0, ratioDcDn);
    // pop->diff_coef_pop_hat = pop->diff_coef/sim->diff_coef_oxygen; //CHANGED ON 2nd DECEMBER TO include diff ratio parameter to do barrido de parametros 
    pop->diff_coef_pop_hat = sim->diffusion_ratio; 
    
    // pop->diff_coef_pop_hat = ((pop->diff_coef)*(pop->tau_p))/((sim->typical_lengthscale)*(sim->typical_lengthscale)); 
    printf("difusion ratio %lf\n",  sim->diffusion_ratio);
    printf("difusion pop %lf\n",  pop->diff_coef_pop_hat);
    pop->diff_coef_pop_hat =pop->diff_coef_pop_hat / (sim->Delta_x_hat * sim->Delta_x_hat);
    sim->diff_coefs_oxygen_hat = sim->diff_coefs_oxygen_hat / (sim->Delta_x_hat * sim->Delta_x_hat);
    printf(" n equilibria %lf\n", pop->n_eq); 

}

// void Rescale_parameters(struct sim_parameters *sim, struct population_params *pop, double ccr)
// {
//     pop->death_rate_hat = pop->death_rate * pop->tau_p;
//     // p->aminus_hat = p->a_minus/ p->tau_p;
//     pop->a_minus_hat = pop->a_minus / pop->tau_p;
//     sim->diff_coefs_oxygen_hat = sim->diff_coef_oxygen / pop->diff_coef;
//     sim->k_decay_hat = sim->k_decay * pop->tau_p;
//     sim->k_consumption_hat = sim->k_consumption * pop->tau_p * pop->n_eq;
//     sim->source_oxygen_hat = sim->source_oxygen * pop->tau_p / sim->c_eq;
//     sim->typical_lengthscale = sqrt(pop->diff_coef * pop->tau_p);

//     sim->critical_oxy_hat = ccr / sim->c_eq;

//     sim->Delta_x_hat = sim->delta_x / sim->typical_lengthscale;
//     // sim->Delta_x_hat =  1.0 /N_SUB_L; 

//     // sim->Delta_t_hat = sim->delta_t / pop->tau_p;
//     sim->Delta_t_hat = 1 / N_SUB_CYCLES; // el numero de pasos en los que quiero dividir cada ciclo celular. Cambiar segun el metodo numerico. 

//     pop->diff_coef_pop_hat = 1.0 / (sim->Delta_x_hat * sim->Delta_x_hat);
//     sim->diff_coefs_oxygen_hat = sim->diff_coefs_oxygen_hat / (sim->Delta_x_hat * sim->Delta_x_hat);

//     // CFL condition
//     // sim->CFL_number = fmin(1.0 / (6 * sim->diff_coefs_ratio),
//     //                        fmin(1.0 / (6 * pop->diff_coef_eff),
//     //                             fmin(1.0 / (1.0 + sim->k_decay_hat), 1.0 / (1.0 + pop->death_rate_hat))));

//                                 // --- Print results ---
//     // printf("Computed dimensionless parameters:\n");
//     // printf("  pop->death_rate_hat    = %.6e\n", pop->death_rate_hat);
//     // printf("  pop->a_minus_hat       = %.6e\n", pop->a_minus_hat);
//     // printf("  sim->diff_coefs_ratio  = %.6e\n", sim->diff_coefs_ratio);
//     // printf("  sim->k_decay_hat       = %.6e\n", sim->k_decay_hat);
//     // printf("  sim->k_consumption_hat = %.6e\n", sim->k_consumption_hat);
//     // printf("  sim->source_oxygen_hat = %.6e\n", sim->source_oxygen_hat);
//     // printf("  sim->typical_lengthscale = %.6e [X]\n", sim->typical_lengthscale);
//     // printf("  sim->critical_oxy_hat  = %.6e\n", sim->critical_oxy_hat);
//     // printf("  sim->Delta_x_hat       = %.6e\n", sim->Delta_x_hat);
//     // printf("  sim->Delta_t_hat       = %.6e\n", sim->Delta_t_hat);
//     // printf("  pop->diff_coef_eff     = %.6e\n", pop->diff_coef_eff);
//     // printf("  sim->CFL_number        = %.6e\n", sim->CFL_number);
// }


// ======================================================
// Genera matriz de intervalos de terapia
// Cada fila: [t_inicio, t_fin]
// ======================================================
gsl_matrix *Therapy_Intervals(double t_total, double t_therapy, double t_interval)
{
    // Calcular cuántos ciclos caben en el tiempo total
    int n_ciclos = (int)(t_total / t_interval) + 1;

    // Crear matriz n_cifclos x 2
    gsl_matrix *intervalos = gsl_matrix_alloc(n_ciclos, 2);

    double t_inicio = 0.0;
    int i = 0;

    while (t_inicio < t_total && i < n_ciclos)
    {
        double t_fin = t_inicio + t_therapy;

        if (t_fin > t_total)
            t_fin = t_total;

        gsl_matrix_set(intervalos, i, 0, t_inicio);
        gsl_matrix_set(intervalos, i, 1, t_fin);

        t_inicio += t_interval;
        i++;
    }

    // Si el último ciclo excedió el total, reducimos la matriz
    if (i < n_ciclos)
    {
        gsl_matrix *resized = gsl_matrix_alloc(i, 2);
        for (int j = 0; j < i; j++)
        {
            gsl_matrix_set(resized, j, 0, gsl_matrix_get(intervalos, j, 0));
            gsl_matrix_set(resized, j, 1, gsl_matrix_get(intervalos, j, 1));
        }
        gsl_matrix_free(intervalos);
        intervalos = resized;
    }

    return intervalos;
}

// =======================================================
// Ejemplo de escritura de información de depuración
// usando las nuevas estructuras de parámetros
// =======================================================

void Write_Debug_Info(FILE *MESSAGES,
                      const char *exe_name,
                      const char *init_pop_file,
                      const char *init_oxy_file,
                      const char *pars_pop1_file,
                      const char *pars_pop2_file,
                      const char *pars_sim_file,
                      struct sim_parameters *sim,
                      struct population_params *pop1,
                      struct population_params *pop2)
{
    fprintf(MESSAGES, "# Debug info:\n\n");

    fprintf(MESSAGES, "# Data generated with the following executable: %s\n", exe_name);
    fprintf(MESSAGES, "# Initial condition file (population ages): %s\n", init_pop_file);
    fprintf(MESSAGES, "# Initial condition file (oxygen): %s\n", init_oxy_file);
    fprintf(MESSAGES, "# Population 1 parameters file: %s\n", pars_pop1_file);
    fprintf(MESSAGES, "# Population 2 parameters file: %s\n", pars_pop2_file);
    fprintf(MESSAGES, "# Simulation parameters file: %s\n\n", pars_sim_file);

    fprintf(MESSAGES, "# Default unit system: S.I. (seconds, meters, moles)\n");
    fprintf(MESSAGES, "# Let X = space, T = time, M = quantity of substance\n\n");

    // --- Parámetros globales de la simulación ---
    fprintf(MESSAGES, "# --- SIMULATION PARAMETERS ---\n");
    fprintf(MESSAGES, "# Grid step (delta_x): %.6lf X\n", sim->delta_x);
    fprintf(MESSAGES, "# Time step (delta_t): %.6lf T\n", sim->delta_t);
    fprintf(MESSAGES, "# Total simulation time (t_total): %.6lf T\n", sim->tStop);
    fprintf(MESSAGES, "# Number of spatial grid points: %ld\n", sim->n_xslots);
    fprintf(MESSAGES, "# Number of output files: %ld\n\n", sim->n_files);

    fprintf(MESSAGES, "# Oxygen parameters:\n");
    fprintf(MESSAGES, "#   k_decay: %.10lf T^-1\n", sim->k_decay);
    fprintf(MESSAGES, "#   k_consumption: %.10lf X T^-1 M^-1\n", sim->k_consumption);
    fprintf(MESSAGES, "#   source_oxygen: %.10lf M X^-1 T^-1\n", sim->source_oxygen);
    fprintf(MESSAGES, "#   diff_coef_oxygen: %.10lf X^2/T\n\n", sim->diff_coef_oxygen);
    // fprintf(MESSAGES, "#  ceq=%.10lf M X^-1\n", sim->c_eq);

    fprintf(MESSAGES, "# Therapy parameters:\n");
    fprintf(MESSAGES, "#   therapy_interval: %.4lf T\n", sim->therapy_interval);
    fprintf(MESSAGES, "#   therapy_duration: %.4lf T\n", sim->therapy_duration);
    fprintf(MESSAGES, "#   survival_fraction: %.4lf\n\n", sim->survival_fraction);
    fprintf(MESSAGES, "#   therapy dose: %.4lf\n\n", sim->therapy_dose);

    // --- Población 1 ---
    fprintf(MESSAGES, "# --- POPULATION 1 PARAMETERS ---\n");
    fprintf(MESSAGES, "# Diffusion coefficient: %.10lf X^2/T\n", pop1->diff_coef);
    fprintf(MESSAGES, "# Death rate: %.10lf T^-1\n", pop1->death_rate);
    fprintf(MESSAGES, "# a_minus: %.10lf T\n", pop1->a_minus);
    fprintf(MESSAGES, "# tau_p: %.10lf T\n", pop1->tau_p);
    // fprintf(MESSAGES, "#neq=%lf M X^-1, ceq=%.10lf M X^-1\n", pop1->n_eq, pop1->c_eq);

    // --- Población 2 ---
    fprintf(MESSAGES, "# --- POPULATION 2 PARAMETERS ---\n");
    fprintf(MESSAGES, "# Diffusion coefficient: %.10lf X^2/T\n", pop2->diff_coef);
    fprintf(MESSAGES, "# Death rate: %.10lf T^-1\n", pop2->death_rate);
    fprintf(MESSAGES, "# a_minus: %.10lf T\n", pop2->a_minus);
    fprintf(MESSAGES, "# tau_p: %.10lf T\n", pop2->tau_p);
    // fprintf(MESSAGES, "#neq=%lf M X^-1, ceq=%.10lf M X^-1\n", pop2->n_eq, pop2->c_eq);

    fprintf(MESSAGES, "# End of debug info.\n\n");
}

#include <math.h>

void Initialize_population_gaussian(double *density_population_1,
                                     int n_xslots)
{
    int i;

    double n_seed = 12.0;   // < 20
    double x0 = 0.0;       // centro del tumor inicial
    double sigma = 8.0;     // anchura

    for (i = 0; i < n_xslots; i++)
    {
        double dx = i - x0;
        density_population_1[i] = n_seed * exp(-(dx*dx)/(2.0*sigma*sigma));
    }
}
void Initialize_oxygen_smooth(double *oxygen,
                              double *density_population_1,
                              int n_xslots,
                              double S,
                              double k1,
                              double k2)
{
    int i;
    double c_eq = S / (k1 * 20.0 + k2); // equilibrio tumoral

    for (i = 0; i < n_xslots; i++)
    {
        double n = density_population_1[i];
        oxygen[i] = c_eq + (1.0 - c_eq) * exp(-n / 5.0);

        if (oxygen[i] > 1.0) oxygen[i] = 1.0;
        if (oxygen[i] < 0.0) oxygen[i] = 0.0;
    }
}

