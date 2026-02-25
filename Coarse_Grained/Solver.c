#include "Header.h"

void tridiag_neumann0(double alpha, double b, double gamma, double *n_cells, int size, gsl_vector *lower, gsl_vector *main, gsl_vector *upper)
{
    // Fill main diagonal with 1 + 2 * alpha - gamma - b * n_cells
    double main_value = 1 + 2 * alpha - gamma;
    for (int i = 0; i < size; ++i)
    {
        gsl_vector_set(main, i, main_value - b * n_cells[i]);
    }

    // Fill lower diagonal: -alpha except the last element (-2 * alpha)
    for (int i = 0; i < size - 1; ++i)
    {
        gsl_vector_set(lower, i, (i == size - 2) ? -2 * alpha : -alpha);
    }

    // Fill upper diagonal: -alpha, except the first element (-2 * alpha)
    gsl_vector_set(upper, 0, -2 * alpha);
    for (int i = 1; i < size - 1; ++i)
    {
        gsl_vector_set(upper, i, -alpha);
    }
}

void tridiag_neumann_damaged(double alpha, double b, double gamma, double d, double *n_cells, double *killed_to_damaged, int size, gsl_vector *lower, gsl_vector *main, gsl_vector *upper)
{
    // Fill main diagonal with 1 + 2 * alpha - gamma - b * n_cells
    double main_value = 1 + 2 * alpha - gamma;
    for (int i = 0; i < size; ++i)
    {
        gsl_vector_set(main, i, main_value - b * killed_to_damaged[i]);

    }

    // Fill lower diagonal: -alpha except the last element (-2 * alpha)
    for (int i = 0; i < size - 1; ++i)
    {
        gsl_vector_set(lower, i, (i == size - 2) ? -2 * alpha : -alpha);
    }

    // Fill upper diagonal: -alpha, except the first element (-2 * alpha)
    gsl_vector_set(upper, 0, -2 * alpha);
    for (int i = 1; i < size - 1; ++i)
    {
        gsl_vector_set(upper, i, -alpha);
    }
}
void cn_neumann0(gsl_matrix *A, int size)
{

    // Set Crank-Nicolson matrix with Neumann BC = 0
    for (int i = 0; i < size; ++i)
    {
        if (i == 0)
        {
            gsl_matrix_set(A, i, i, -2); // First diagonal
            if (i < size - 1)
            {
                gsl_matrix_set(A, i, i + 1, 2); // First super-diagonal
            }
        }
        else if (i == size - 1)
        {
            gsl_matrix_set(A, i, i - 1, 2); // Last sub-diagonal
            gsl_matrix_set(A, i, i, -2);    // Last diagonal
        }
        else
        {
            gsl_matrix_set(A, i, i - 1, 1); // Sub-diagonal
            gsl_matrix_set(A, i, i, -2);    // Main diagonal
            gsl_matrix_set(A, i, i + 1, 1); // Super-diagonal
        }
    }
    // gsl_matrix_set_zero(A);

    // // Neumann BC at left boundary (row 0)
    // gsl_matrix_set(A, 0, 0, -2.0 );
    // gsl_matrix_set(A, 0, 1,  2.0 );

    // // Interior rows
    // for (int i = 1; i < size - 1; ++i) {
    //     gsl_matrix_set(A, i, i - 1,  1.0 );
    //     gsl_matrix_set(A, i, i,     -2.0 );
    //     gsl_matrix_set(A, i, i + 1,  1.0);
    // }

    // // Dirichlet BC at right boundary (row size - 1)
    // gsl_matrix_set(A, size - 1, size - 1, -2.0);  // enforce n = 0
}
// Function to create a diagonal matrix from an input array
void create_diagonal_matrix(gsl_matrix *A, double *diagonal_values, int size)
{
    for (int i = 0; i < size; ++i)
    {
        // Set the diagonal elements
        gsl_matrix_set(A, i, i, diagonal_values[i]);

        // Set off-diagonal elements to 0 (this is implicitly done)
        for (int j = 0; j < size; ++j)
        {
            if (i != j)
            {
                gsl_matrix_set(A, i, j, 0);
            }
        }
    }
}

void EvalPopulation(struct sim_parameters *sim,
                    struct population_params *pop,
                    double *kpop, // rhs readout
                    double *density_previous,
                    double *division_threshold)
{

    long x_slot;
    double eigenvalue;
    // Note that the eigenvalue depends on space actually
    long n_xslots;
    double death_rate;
    double tau_p;
    double survival_rate;
    double diff_coef_pop;

    n_xslots = (sim->n_xslots);
    death_rate = (pop->death_rate_hat);
    tau_p = (pop->tau_p);
    survival_rate = (sim->survival_rate);
    diff_coef_pop = (pop->diff_coef_pop_hat);
    // delta_x=(p->Delta_x_hat);
    double *pop_next = malloc(n_xslots * sizeof(double));

    for (x_slot = 1; x_slot < n_xslots - 1; x_slot++)
    {

        eigenvalue = Get_Eigenvalue(division_threshold,
                                    x_slot,
                                    death_rate,
                                    tau_p,
                                    survival_rate);

        pop_next[x_slot] = density_previous[x_slot] * eigenvalue + (density_previous[x_slot - 1] + density_previous[x_slot + 1] - 2 * density_previous[x_slot]) * diff_coef_pop;
    };
    x_slot = 0;
    eigenvalue = Get_Eigenvalue(division_threshold,
                                x_slot,
                                death_rate,
                                tau_p,
                                survival_rate);
    pop_next[x_slot] = density_previous[x_slot] * eigenvalue + (density_previous[x_slot + 1] - density_previous[x_slot]) * diff_coef_pop;

    x_slot = n_xslots - 1;
    eigenvalue = Get_Eigenvalue(division_threshold,
                                x_slot,
                                death_rate,
                                tau_p,
                                survival_rate);
    pop_next[x_slot] = density_previous[x_slot] * eigenvalue + (density_previous[x_slot - 1] - density_previous[x_slot]) * diff_coef_pop;

    for ( x_slot = 0; x_slot < n_xslots; x_slot++)
    {
       density_previous[x_slot] = pop_next[x_slot]; 
    }
    

}; // end EvalPopulation(_targeted)

void EvalOxygen(struct sim_parameters *params,
                double *koxy,                 // rhs readout
                double *oxygen_concentration, // old status oxygen
                double *density_of_individuals)
{

    double diffusion, reaction;
    long x_slot;

    struct sim_parameters *p;

    double k_consumption;
    double k_decay;
    double diff_coef;
    double source_oxygen;
    long n_xslots;
    double delta_x;
    p = (struct sim_parameters *)params;

    k_consumption = (p->k_consumption_hat);
    k_decay = (p->k_decay_hat);
    diff_coef = (p->diff_coefs_oxygen_hat);
    source_oxygen = (p->source_oxygen_hat);
    n_xslots = (p->n_xslots);
    delta_x = (p->Delta_x_hat);

    for (x_slot = 1; x_slot < n_xslots - 1; x_slot++)
    {

        reaction = source_oxygen - k_consumption * oxygen_concentration[x_slot] * density_of_individuals[x_slot] - k_decay * oxygen_concentration[x_slot];

        diffusion = oxygen_concentration[x_slot - 1] + oxygen_concentration[x_slot + 1] - 2 * oxygen_concentration[x_slot];

        koxy[x_slot] = reaction + diff_coef * diffusion / (delta_x * delta_x);

    }; // end for
    x_slot = 0;
    koxy[x_slot] = source_oxygen - k_consumption * oxygen_concentration[x_slot] * density_of_individuals[x_slot] - k_decay * oxygen_concentration[x_slot] + diff_coef * (oxygen_concentration[x_slot + 1] - oxygen_concentration[x_slot]);
    x_slot = n_xslots - 1;
    koxy[x_slot] = source_oxygen - k_consumption * oxygen_concentration[x_slot] * density_of_individuals[x_slot] - k_decay * oxygen_concentration[x_slot] + diff_coef * (oxygen_concentration[x_slot - 1] - oxygen_concentration[x_slot]);

}; // End EvalOxygen

void EvalPop_CN(struct sim_parameters *sim,
                struct population_params *pop,
                double dt,
                double *density_of_individuals,
                double *division_threshold, double *lambda,
                double alpha, double b, double gamma, double *oxygen_concentration)
{

    long x_slot;
    int n_xslots;
    double death_rate;
    double tau_p;
    double survival_rate;

    n_xslots = (sim->n_xslots);
    death_rate = (pop->death_rate);
    tau_p = (pop->tau_p);
    survival_rate = (sim->survival_rate);

    // printf("survival rate %lf \n", survival_rate);
    double c_critic = (sim->critical_oxy_hat)*(sim->c_eq);
    // double n_eq = (p->n_eq);
    double n_eq = 1.000000;
    double c_eq = (sim->c_eq);
    double r = 0.0018507748254660047;
    // printf("INSIDE EVAL POP");

    // printf("taup %lf\n", tau_p);
    // printf("survival rate %lf\n", survival_rate);
    
    // printf("div threshold %lf\n", division_threshold[0]);

    // Note that the eigenvalue depends on space actually
    //  Compute the eigenvalue for each spatial slot. This array will be in the diagonal matrix
    for (x_slot = 0; x_slot < n_xslots; x_slot++)
    {

        lambda[x_slot] = tau_p*Get_Eigenvalue(division_threshold,
                                        x_slot,
                                        death_rate,
                                        tau_p,
                                        survival_rate);
        // lambda[x_slot] = tau_p*Get_Eigenvalue_ArcTan(oxygen_concentration[x_slot], sim, pop);
        // printf("lambda is %lf\n", lambda[x_slot]); 
    };

    // printf("lambda %lf\n", lambda[0]);
    // Allocate memory for matrices and vectors
    gsl_matrix *A = gsl_matrix_calloc(n_xslots, n_xslots);
    gsl_matrix *I = gsl_matrix_calloc(n_xslots, n_xslots);

    // Check if memory allocation was successful
    if (!A || !I)
    {
        fprintf(stderr, "Memory allocation failed for A and I!\n");
        exit(1); // Exit if memory allocation fails
    }

    cn_neumann0(A, n_xslots);
    gsl_matrix_set_identity(I);

    gsl_matrix *D = gsl_matrix_calloc(n_xslots, n_xslots);
    gsl_matrix *rhs = gsl_matrix_calloc(n_xslots, n_xslots);
    gsl_vector *S = gsl_vector_calloc(n_xslots);
    gsl_vector *cj = gsl_vector_calloc(n_xslots);
    gsl_vector *lower = gsl_vector_calloc(n_xslots - 1);
    gsl_vector *main = gsl_vector_calloc(n_xslots);
    gsl_vector *upper = gsl_vector_calloc(n_xslots - 1);
    gsl_vector *c_new = gsl_vector_calloc(n_xslots);

    // Check if memory allocation was successful
    if (!D || !rhs || !S || !cj || !lower || !main || !upper || !c_new)
    {
        fprintf(stderr, "Memory allocation failed!\n");
        exit(1); // Exit if memory allocation fails
    }

    gsl_matrix_scale(A, alpha);

    // Constructing (1+gamma)Id = I1

    gsl_matrix_scale(I, 1 + gamma);

    // Construct diagonal matrix D
    create_diagonal_matrix(D, lambda, n_xslots);
    gsl_matrix_scale(D, b);

    // Set source term vector S
    gsl_vector_set_all(S, 0);

    // Sum of all terms for rhs: [(1+gamma)I + alpha A + diag(nj) beta] * c_j
    gsl_matrix_memcpy(rhs, A);
    gsl_matrix_add(rhs, I);
    gsl_matrix_add(rhs, D);

    // Copy oxygen_concentration to cj vector
    for (int i = 0; i < n_xslots; ++i)
    {
        gsl_vector_set(cj, i, density_of_individuals[i]);
    }

    // Multiply the terms and store in S
    gsl_blas_dgemv(CblasNoTrans, 1.0, rhs, cj, 1.0, S);
    // gsl_blas_dgemv(CblasNoTrans, 1.0, rhs, cj, 1.0, S);

    // printf("dt %e \n", dt);
    //  // Fill the tridiagonal matrix components for the LHS
    tridiag_neumann0(alpha, b, gamma, lambda, n_xslots, lower, main, upper);

    // Solve the system using tridiagonal solver
    gsl_linalg_solve_tridiag(main, upper, lower, S, c_new);

    for (size_t i = 0; i < n_xslots; ++i)
    {
        density_of_individuals[i] = gsl_vector_get(c_new, i);
        // fprintf(stdout,"oxygen at position %ld is %e", i, oxygen_concentration[i]);
    }
    // printf("density of individuals %lf \n", density_of_individuals[0]); 
    gsl_matrix_free(D);
    gsl_matrix_free(rhs);
    gsl_vector_free(S);
    gsl_vector_free(cj);
    gsl_vector_free(lower);
    gsl_vector_free(main);
    gsl_vector_free(upper);
    gsl_vector_free(c_new);
    gsl_matrix_free(A);
    gsl_matrix_free(I);

}; // end EvalPopulation(_targeted)

void EvalPop_CN2(struct sim_parameters *sim,
                struct population_params *pop,
                double dt,
                double *density_of_individuals,
                double *division_threshold, double *lambda,
                double alpha, double b, double gamma, double *oxygen_concentration)
{

    long x_slot;
    int n_xslots;
    double death_rate;
    double tau_p;
    double survival_rate;

    n_xslots = (sim->n_xslots);
    death_rate = (pop->death_rate);
    tau_p = (pop->tau_p);
    survival_rate = (sim->survival_rate);

    // printf("survival rate %lf \n", survival_rate);
    double c_critic = (sim->critical_oxy_hat)*(sim->c_eq);
    // double n_eq = (p->n_eq);
    double n_eq = 1.000000;
    double c_eq = (sim->c_eq);
    double r = 0.0018507748254660047;
    // printf("INSIDE EVAL POP");

    // printf("taup %lf\n", tau_p);
    // printf("survival rate %lf\n", survival_rate);
    
    // printf("div threshold %lf\n", division_threshold[0]);

    // Note that the eigenvalue depends on space actually
    //  Compute the eigenvalue for each spatial slot. This array will be in the diagonal matrix
    for (x_slot = 0; x_slot < n_xslots; x_slot++)
    {

        // lambda[x_slot] = tau_p*Get_Eigenvalue(division_threshold,
        //                                 x_slot,
        //                                 death_rate,
        //                                 tau_p,
        //                                 survival_rate);
        lambda[x_slot] = 1.6 * tau_p*Get_Eigenvalue_ArcTan(oxygen_concentration[x_slot], sim, pop);
        // printf("lambda is %lf\n", lambda[x_slot]); 
    };

    // printf("lambda %lf\n", lambda[0]);
    // Allocate memory for matrices and vectors
    gsl_matrix *A = gsl_matrix_calloc(n_xslots, n_xslots);
    gsl_matrix *I = gsl_matrix_calloc(n_xslots, n_xslots);

    // Check if memory allocation was successful
    if (!A || !I)
    {
        fprintf(stderr, "Memory allocation failed for A and I!\n");
        exit(1); // Exit if memory allocation fails
    }

    cn_neumann0(A, n_xslots);
    gsl_matrix_set_identity(I);

    gsl_matrix *D = gsl_matrix_calloc(n_xslots, n_xslots);
    gsl_matrix *rhs = gsl_matrix_calloc(n_xslots, n_xslots);
    gsl_vector *S = gsl_vector_calloc(n_xslots);
    gsl_vector *cj = gsl_vector_calloc(n_xslots);
    gsl_vector *lower = gsl_vector_calloc(n_xslots - 1);
    gsl_vector *main = gsl_vector_calloc(n_xslots);
    gsl_vector *upper = gsl_vector_calloc(n_xslots - 1);
    gsl_vector *c_new = gsl_vector_calloc(n_xslots);

    // Check if memory allocation was successful
    if (!D || !rhs || !S || !cj || !lower || !main || !upper || !c_new)
    {
        fprintf(stderr, "Memory allocation failed!\n");
        exit(1); // Exit if memory allocation fails
    }

    gsl_matrix_scale(A, alpha);

    // Constructing (1+gamma)Id = I1

    gsl_matrix_scale(I, 1 + gamma);

    // Construct diagonal matrix D
    create_diagonal_matrix(D, lambda, n_xslots);
    gsl_matrix_scale(D, b);

    // Set source term vector S
    gsl_vector_set_all(S, 0);

    // Sum of all terms for rhs: [(1+gamma)I + alpha A + diag(nj) beta] * c_j
    gsl_matrix_memcpy(rhs, A);
    gsl_matrix_add(rhs, I);
    gsl_matrix_add(rhs, D);

    // Copy oxygen_concentration to cj vector
    for (int i = 0; i < n_xslots; ++i)
    {
        gsl_vector_set(cj, i, density_of_individuals[i]);
    }

    // Multiply the terms and store in S
    gsl_blas_dgemv(CblasNoTrans, 1.0, rhs, cj, 1.0, S);
    // gsl_blas_dgemv(CblasNoTrans, 1.0, rhs, cj, 1.0, S);

    // printf("dt %e \n", dt);
    //  // Fill the tridiagonal matrix components for the LHS
    tridiag_neumann0(alpha, b, gamma, lambda, n_xslots, lower, main, upper);

    // Solve the system using tridiagonal solver
    gsl_linalg_solve_tridiag(main, upper, lower, S, c_new);

    for (size_t i = 0; i < n_xslots; ++i)
    {
        density_of_individuals[i] = gsl_vector_get(c_new, i);
        // fprintf(stdout,"oxygen at position %ld is %e", i, oxygen_concentration[i]);
    }
    // printf("density of individuals %lf \n", density_of_individuals[0]); 
    gsl_matrix_free(D);
    gsl_matrix_free(rhs);
    gsl_vector_free(S);
    gsl_vector_free(cj);
    gsl_vector_free(lower);
    gsl_vector_free(main);
    gsl_vector_free(upper);
    gsl_vector_free(c_new);
    gsl_matrix_free(A);
    gsl_matrix_free(I);

}; // end EvalPopulation(_targeted)

void EvalDamagedPop_CN(struct sim_parameters *sim,
                       struct population_params *pop1,
                       struct population_params *pop2,
                       double dt,

                       double *density_of_individuals,
                       double *damaged_cells,
                       double *division_threshold_pop1,
                       double *division_threshold_pop2,
                       double *lambda, double *lambda_pop2, double *lambda_max,
                       double alpha, double b, double gamma, double d, double *oxygen_concentration)
{

    long x_slot;
    int n_xslots;
    double death_rate_pop1;
    double tau_p;
    double survival_rate;

    n_xslots = (sim->n_xslots);
    death_rate_pop1 = (pop1->death_rate_hat);
    tau_p = (pop1->tau_p);
    survival_rate = (sim->survival_rate);
    double death_rate_pop2 = (pop2->death_rate_hat);
    double c_critic = (sim->critical_oxy_hat);
    // double n_eq = (p->n_eq);
    // double n_eq = 1.000000;
    double c_eq = (sim->c_eq);
    double damaged_fraction = (sim->survival_fraction);

    double *killed_to_damaged;
    if ((killed_to_damaged = (double *)malloc(n_xslots * sizeof(double))) == NULL)
    {
        fprintf(stderr, "Error, memory could not be assigned \n");
        exit(1);
    };
    gsl_vector *S = gsl_vector_calloc(n_xslots);

    // double r =0.0018507748254660047 ;
    // Note that the eigenvalue depends on space actually
    //  Compute the eigenvalue for each spatial slot. This array will be in the diagonal matrix
    for (x_slot = 0; x_slot < n_xslots; x_slot++)
    {

        lambda[x_slot] = Get_Eigenvalue(division_threshold_pop1,
                                        x_slot,
                                        death_rate_pop1,
                                        tau_p,
                                        survival_rate);
        // lambda_max[x_slot] = Get_Eigenvalue(division_threshold,
        //                                     x_slot,
        //                                     death_rate,
        //                                     tau_p,
        //                                     1);
        lambda_pop2[x_slot] = Get_Eigenvalue(division_threshold_pop2,
                                             x_slot,
                                             death_rate_pop2,
                                             tau_p,
                                             survival_rate);
        // lambda_pop2[x_slot] = 0.0; // no births for damaged cells
        // killed_to_damaged[x_slot] = dt * damaged_fraction * ((lambda_max[x_slot] - lambda[x_slot]) * density_of_individuals[x_slot]);
        killed_to_damaged[x_slot] = dt * damaged_fraction * (1 - survival_rate) * density_of_individuals[x_slot] *
                                    (lambda[x_slot] + death_rate_pop1) / (2 * survival_rate - 1);
        gsl_vector_set(S, x_slot, killed_to_damaged[x_slot]);
    }
    // double hola = lambda_pop2[0] * damaged_cells[0] + killed_to_damaged[0];
    //     if (hola < 0)
    //     {
    //        printf("hola is cero \n");
    //  }

    // Allocate memory for matrices and vectors
    gsl_matrix *A = gsl_matrix_calloc(n_xslots, n_xslots);
    gsl_matrix *I = gsl_matrix_calloc(n_xslots, n_xslots);

    // Check if memory allocation was successful
    if (!A || !I)
    {
        fprintf(stderr, "Memory allocation failed for A and I!\n");
        exit(1); // Exit if memory allocation fails
    }

    cn_neumann0(A, n_xslots);
    gsl_matrix_set_identity(I);

    gsl_matrix *D = gsl_matrix_calloc(n_xslots, n_xslots);
    gsl_matrix *D2 = gsl_matrix_calloc(n_xslots, n_xslots);

    gsl_matrix *rhs = gsl_matrix_calloc(n_xslots, n_xslots);
    gsl_vector *cj = gsl_vector_calloc(n_xslots);
    gsl_vector *lower = gsl_vector_calloc(n_xslots - 1);
    gsl_vector *main = gsl_vector_calloc(n_xslots);
    gsl_vector *upper = gsl_vector_calloc(n_xslots - 1);
    gsl_vector *c_new = gsl_vector_calloc(n_xslots);

    // Check if memory allocation was successful
    if (!D || !rhs || !S || !cj || !lower || !main || !upper || !c_new)
    {
        fprintf(stderr, "Memory allocation failed!\n");
        exit(1); // Exit if memory allocation fails
    }

    gsl_matrix_scale(A, alpha);

    // Constructing (1+gamma)Id = I1
    gsl_matrix_scale(I, 1 + gamma);

    // Construct diagonal matrix D for lambda m
    create_diagonal_matrix(D, lambda_pop2, n_xslots);
    gsl_matrix_scale(D, b);
    // create_diagonal_matrix(D2, killed_to_damaged, n_xslots);
    // printf("killed to damaged array %.10lf \n ", killed_to_damaged[0]);

    // printf("killed to damaged matrix %.10lf \n ", gsl_matrix_get(D2, 0,0));

    // gsl_matrix_scale(D2, d);
    // printf("killed to damaged after multiplication by d %.10lf \n ", gsl_matrix_get(D2, 0,0));

    // gsl_vector_set_all(S, 0);

    // Sum of all terms for rhs: [(1+gamma)I + alpha A + diag(nj) beta] * c_j
    gsl_matrix_memcpy(rhs, A);
    gsl_matrix_add(rhs, I);
    gsl_matrix_add(rhs, D);
    // gsl_matrix_add(rhs, D2);
    // printf("killed to damaged matrix %.10lf \n ", gsl_matrix_get(rhs, 0,0));

    // Copy oxygen_concentration to cj vector
    for (int i = 0; i < n_xslots; ++i)
    {
        gsl_vector_set(cj, i, damaged_cells[i]);
    }
    // Multiply the terms and store in S
    gsl_blas_dgemv(CblasNoTrans, 1.0, rhs, cj, 1.0, S);
    // for (int i = 0; i < n_xslots; ++i)
    // gsl_vector_set(S, i, gsl_vector_get(S, i) + killed_to_damaged[i]);
    // gsl_blas_dgemv(CblasNoTrans, 1.0, rhs, cj, 1.0, S);
    // printf(" vector s %.10lf n", gsl_vector_get(S, 0));
    // printf("dt %e \n", dt);
    //  // Fill the tridiagonal matrix components for the LHS
    //  // Fill the tridiagonal matrix components for the LHS

    tridiag_neumann_damaged(alpha, b, gamma, d, damaged_cells, killed_to_damaged, n_xslots, lower, main, upper);
    
    // Solve the system using tridiagonal solver
    gsl_linalg_solve_tridiag(main, upper, lower, S, c_new);

    for (size_t i = 0; i < n_xslots; ++i)
    {
        damaged_cells[i] = gsl_vector_get(c_new, i);
        printf("damaged cells %.10lf \n", damaged_cells[i]);
    }
    // for (size_t i = 0; i < n_xslots; ++i)
    // {
    //     if (gsl_vector_get(c_new, i) < 0.0)
    //     {
    //         gsl_vector_set(c_new, i, 0.0);
    //     }
    //     damaged_cells[i] = gsl_vector_get(c_new, i);
    // }
    // for (int i = 0; i < n_xslots; ++i)
    // {
    //     double diag = gsl_matrix_get(rhs, i, i);
    //     double sum_off = 0;
    //     for (int j = 0; j < n_xslots; ++j)
    //     {
    //         if (i != j)
    //             sum_off += fabs(gsl_matrix_get(rhs, i, j));
    //     }
    //     if (diag < sum_off)
    //     {
    //         printf("Row %d: Not diagonally dominant (diag: %.6f, off: %.6f)\n", i, diag, sum_off);
    //     }
    // }
    // if (damaged_cells[0] < 0)
    // {
    //     printf("hola \n");
    //     printf("killed to damaged%.10lf \n", killed_to_damaged[x_slot]);
    //     printf("lambda normal %.10lf \n", lambda[x_slot]);
    //     printf("lambda m %.10lf \n", lambda_m[x_slot]);
    //     printf("lambda fs = 1%.10lf \n", lambda_m[x_slot]);
    //     printf("division threshold n  %.10lf \n", division_threshold[x_slot]);
    //     printf("division threshold m  %.10lf \n", division_threshold_m[x_slot]);

    //     printf("resta lambdas %.10lf \n", (lambda_max[x_slot] - lambda[x_slot]));
    //     printf(" density %.10lf \n", density_of_individuals[x_slot]);

    //     printf("resta por density %.10lf \n", (lambda_max[x_slot] - lambda[x_slot]) * density_of_individuals[x_slot]);
    // }

    gsl_matrix_free(D);
    gsl_matrix_free(rhs);
    gsl_vector_free(S);
    gsl_vector_free(cj);
    gsl_vector_free(lower);
    gsl_vector_free(main);
    gsl_vector_free(upper);
    gsl_vector_free(c_new);
    gsl_matrix_free(A);
    gsl_matrix_free(I);
    gsl_matrix_free(D2);
    free(killed_to_damaged);

}; // end EvalPopulation(_targeted)
// void EvalDamagedPop_Euler(struct sim_parameters *sim,
//                           struct population_params *pop1,
//                           struct population_params *pop2,
//                           double dt,
//                           double *density_of_individuals,
//                           double *damaged_cells,
//                           double *division_threshold_pop1,
//                           double *division_threshold_pop2,
//                           double *lambda, double *lambda_m, double *lambda_max,
//                           double alpha, double b, double gamma, double d, double *oxygen_concentration)
// {
//     long x_slot;

//     int n_xslots = sim->n_xslots;
//     double death_rate_pop1 = pop1->death_rate_hat;
//     double death_rate_pop2 = pop2->death_rate_hat;
//     double tau_p = pop1->tau_p;
//     double survival_rate = sim->survival_fraction;
//     double damaged_fraction = sim->damaged_fraction;
//     double *killed_to_damaged;
//     if ((killed_to_damaged = (double *)malloc(n_xslots * sizeof(double))) == NULL)
//     {
//         fprintf(stderr, "Error, memory could not be assigned \n");
//         exit(1);
//     }

//     double *damaged_next = (double *)malloc(n_xslots * sizeof(double));
//     if (!damaged_next)
//     {
//         fprintf(stderr, "Error: failed to allocate damaged_next\n");
//         exit(1);
//     }

//     // for (x_slot = 0; x_slot < n_xslots; x_slot++)
//     // NEW FORMULA 
//     // {
//     //     lambda[x_slot] = Get_Eigenvalue(division_threshold_pop1, x_slot, death_rate_pop1, tau_p, survival_rate);
//     //     // lambda_max[x_slot] = Get_Eigenvalue(division_threshold_pop1, x_slot, death_rate, tau_p, 1.0);
//     //     lambda_m[x_slot] = Get_Eigenvalue(division_threshold_pop2, x_slot, death_rate_pop2, tau_p, 1.0);
//     //     // lambda_m[x_slot] = Get_Eigenvalue(division_threshold_m, x_slot, death_rate, tau_p, 1.0); // 0.0;
//     //     // double delta_lambda = lambda_max[x_slot] - lambda[x_slot];
//     //     lambda_m[x_slot] = 0.0;

//     //     double delta_lambda = (1 - survival_rate) * (lambda[x_slot] + death_rate_pop1) / (2 * survival_rate - 1);

//     //     // if (delta_lambda < 0) delta_lambda = 0;
//     //     // double flux =  DAMAGE_FRACTION*(1-survival_rate)*(lambda[x_slot]+death_rate)/(2*survival_rate-1);
//     //     killed_to_damaged[x_slot] = damaged_fraction * delta_lambda * density_of_individuals[x_slot];
//     //     // killed_to_damaged[x_slot] = 0.0;
//     // }

//     for (x_slot = 0; x_slot < n_xslots; x_slot++)
//     {
//         //OLD FORMULA
//         lambda[x_slot] = Get_Eigenvalue(division_threshold_pop1, x_slot, death_rate_pop1, tau_p, survival_rate);
//         lambda_max[x_slot] = Get_Eigenvalue(division_threshold_pop1, x_slot, death_rate_pop1, tau_p, 1.0);
//         // lambda_m[x_slot] = Get_Eigenvalue(division_threshold_pop2, x_slot, death_rate_pop2, tau_p, 1.0);
//         // lambda_m[x_slot] = Get_Eigenvalue(division_threshold_m, x_slot, death_rate, tau_p, 1.0); // 0.0;
//         double delta_lambda = lambda_max[x_slot] - lambda[x_slot];
//         lambda_m[x_slot] = 0.0;

//         // double delta_lambda = (1 - survival_rate) * (lambda[x_slot] + death_rate_pop1) / (2 * survival_rate - 1);

//         // if (delta_lambda < 0) delta_lambda = 0;
//         // double flux =  DAMAGE_FRACTION*(1-survival_rate)*(lambda[x_slot]+death_rate)/(2*survival_rate-1);
//         killed_to_damaged[x_slot] = damaged_fraction * delta_lambda * density_of_individuals[x_slot];
//         // killed_to_damaged[x_slot] = 0.0;
//     }

//     // Euler time step (central difference in space, Neumann BC)
//     for (x_slot = 0; x_slot < n_xslots; x_slot++)
//     {
//         double diffusion = 0.0;
//         if (x_slot == 0)
//         {
//             diffusion = damaged_cells[1] - damaged_cells[0];
//         }
//         else if (x_slot == n_xslots - 1)
//         {
//             diffusion = damaged_cells[n_xslots - 2] - damaged_cells[n_xslots - 1];
//         }
//         else
//         {
//             diffusion = damaged_cells[x_slot + 1] - 2 * damaged_cells[x_slot] + damaged_cells[x_slot - 1];
//         }

//         damaged_next[x_slot] =
//             damaged_cells[x_slot] + dt *
//                                         (lambda_m[x_slot] * damaged_cells[x_slot] +
//                                          killed_to_damaged[x_slot] + alpha * diffusion);

//         // // Enforce non-negativity
//         // if (damaged_next[x_slot] < 0)
//         //     damaged_next[x_slot] = 0.0;
//     }

//     // Copy back
//     for (x_slot = 0; x_slot < n_xslots; x_slot++)
//     {
//         damaged_cells[x_slot] = damaged_next[x_slot];
//     }

//     free(killed_to_damaged);
//     free(damaged_next);
// }
void EvalDamagedPop_Euler(struct sim_parameters *sim,
                          struct population_params *pop1,
                          struct population_params *pop2,
                          double dt,
                          double *density_of_individuals,
                          double *damaged_cells,
                          double *division_threshold_pop1,
                          double *division_threshold_pop2,
                          double *lambda, double *lambda_m, double *lambda_max,
                          double alpha, double b, double gamma, double d,
                          double *oxygen_concentration)
{
    long x_slot;
    int n_xslots = sim->n_xslots;

    double death_rate_pop1 = pop1->death_rate_hat;
    double death_rate_pop2 = pop2->death_rate_hat;
    double tau_p = pop1->tau_p;
    double survival_rate = sim->survival_rate;
    double damaged_fraction = sim->damaged_fraction;

    // printf("\n==============================\n");
    // printf("🔍 DEBUG EvalDamagedPop_Euler\n");
    // printf("==============================\n");
    // printf("dt = %.6e\n", dt);
    // printf("tau_p = %.6e\n", tau_p);
    // printf("death_rate_pop1 = %.6e\n", death_rate_pop1);
    // printf("death_rate_pop2 = %.6e\n", death_rate_pop2);
    // printf("survival_rate = %.6e\n", survival_rate);
    // printf("damaged_fraction = %.6e\n", damaged_fraction);
    // printf("alpha = %.6e, b = %.6e, gamma = %.6e, d = %.6e\n", alpha, b, gamma, d);
    // printf("n_xslots = %d\n", n_xslots);
    // printf("==============================\n");

    double *killed_to_damaged = malloc(n_xslots * sizeof(double));
    double *damaged_next = malloc(n_xslots * sizeof(double));

    if (!killed_to_damaged || !damaged_next)
    {
        fprintf(stderr, "Error: failed to allocate memory in EvalDamagedPop_Euler\n");
        exit(EXIT_FAILURE);
    }

    // --- 1️⃣ Compute eigenvalues and killed_to_damaged ---
    for (x_slot = 0; x_slot < n_xslots; x_slot++)
    {
        lambda[x_slot] = Get_Eigenvalue(division_threshold_pop1, x_slot,
                                        death_rate_pop1, tau_p, survival_rate);
            // double lambda_max = Get_Eigenvalue(division_threshold_pop1, x_slot,
            //                             death_rate_pop1, tau_p, 1.0);
        lambda_m[x_slot] = Get_Eigenvalue(division_threshold_pop2, x_slot,
                                          death_rate_pop2, tau_p, 1.0);

        // For now reset to 0 as in your code
        lambda_m[x_slot] = 0.0;

        double denom = (2.0 * survival_rate - 1.0);
        if (fabs(denom) < 1e-8)
        {
            printf("⚠️ survival_rate near 0.5 at slot %ld (denom %.3e)\n", x_slot, denom);
            denom = 1e-8 * (denom >= 0 ? 1 : -1);
        }

        double delta_lambda = (1.0 - survival_rate) * (lambda[x_slot] + death_rate_pop1) / denom;
        // double delta_lambda = lambda_max -lambda[x_slot] ;

        killed_to_damaged[x_slot] = damaged_fraction * delta_lambda * density_of_individuals[x_slot];

      
    }

    // --- 2️⃣ Euler update ---
    for (x_slot = 0; x_slot < n_xslots; x_slot++)
    {
        double diffusion = 0.0;

        if (x_slot == 0)
            diffusion = damaged_cells[1] - damaged_cells[0];
        else if (x_slot == n_xslots - 1)
            diffusion = damaged_cells[n_xslots - 2] - damaged_cells[n_xslots - 1];
        else
            diffusion = damaged_cells[x_slot + 1] - 2.0 * damaged_cells[x_slot] + damaged_cells[x_slot - 1];

        // damaged_next[x_slot] = damaged_cells[x_slot] +
        //                        dt * (lambda_m[x_slot] * damaged_cells[x_slot] +
        //                              killed_to_damaged[x_slot] + alpha * diffusion);
         damaged_next[x_slot] = damaged_cells[x_slot] +
                               dt * (-death_rate_pop2 * damaged_cells[x_slot] +
                                     killed_to_damaged[x_slot] + alpha * diffusion);

        // Check for NaN / Inf
        if (isnan(damaged_next[x_slot]) || isinf(damaged_next[x_slot]))
        {
            printf("❌ NaN/Inf at damaged_next[%ld]\n", x_slot);
            printf("   damaged_cells=%.3e, lambda_m=%.3e, killed_to_damaged=%.3e, diffusion=%.3e\n",
                   damaged_cells[x_slot], lambda_m[x_slot],
                   killed_to_damaged[x_slot], diffusion);
        }
    }

    // --- 3️⃣ Copy back and verify ---
    for (x_slot = 0; x_slot < n_xslots; x_slot++)
    {
        if (isnan(damaged_next[x_slot]) || isinf(damaged_next[x_slot]))
            printf("⚠️ damaged_next[%ld] still NaN/Inf before copy\n", x_slot);

        damaged_cells[x_slot] = damaged_next[x_slot];
    }

    // --- 4️⃣ Final sanity check ---
    for (x_slot = 0; x_slot < n_xslots; x_slot++)
    {
        if (isnan(damaged_cells[x_slot]) || isinf(damaged_cells[x_slot]))
        {
            printf("❌ Final damaged_cells[%ld] = NaN/Inf\n", x_slot);
            printf("   Possibly due to input data or division by zero earlier.\n");
        }
    }

    free(killed_to_damaged);
    free(damaged_next);

    // printf("==============================\n");
    // printf("✅ Finished EvalDamagedPop_Euler (debug mode)\n");
    // printf("==============================\n\n");
}
void EvalOxy_CN(struct sim_parameters *params, double dt,
                double *density_of_individuals, double *denstity_of_damaged,
                double *oxygen_concentration,
                double alpha, double b, double gamma)
{

    long x_slot;
    int n_xslots;
    double death_rate;
    double tau_p;
    double survival_rate;
    struct sim_parameters *p;
    double source_oxygen;
    p = (struct sim_parameters *)params;
    // printf("1 %lf \n", density_of_individuals[0]);

    n_xslots = (p->n_xslots);
    double *total_cells;
    source_oxygen = params->source_oxygen_hat;
    if ((total_cells = (double *)malloc(n_xslots * sizeof(double))) == NULL)
    {
        fprintf(stderr, "Error, memory could not be assigned \n");
        exit(1);
    };

    for (x_slot = 0; x_slot < n_xslots; x_slot++)
    {
        total_cells[x_slot] = density_of_individuals[x_slot] + denstity_of_damaged[x_slot];
        // printf("1 %lf \n", density_of_individuals[x_slot]);
        // printf("density of damaged %.20lf \n", denstity_of_damaged[x_slot]);
    }

    // Allocate memory for matrices and vectors
    gsl_matrix *A = gsl_matrix_calloc(n_xslots, n_xslots);
    gsl_matrix *I = gsl_matrix_calloc(n_xslots, n_xslots);

    // Check if memory allocation was successful
    if (!A || !I)
    {
        fprintf(stderr, "Memory allocation failed for A and I!\n");
        exit(1); // Exit if memory allocation fails
    }
    cn_neumann0(A, n_xslots);
    gsl_matrix_set_identity(I);

    gsl_matrix *D = gsl_matrix_calloc(n_xslots, n_xslots);
    gsl_matrix *rhs = gsl_matrix_calloc(n_xslots, n_xslots);
    gsl_vector *S = gsl_vector_calloc(n_xslots);
    gsl_vector *cj = gsl_vector_calloc(n_xslots);
    gsl_vector *lower = gsl_vector_calloc(n_xslots - 1);
    gsl_vector *main = gsl_vector_calloc(n_xslots);
    gsl_vector *upper = gsl_vector_calloc(n_xslots - 1);
    gsl_vector *c_new = gsl_vector_calloc(n_xslots);

    // Check if memory allocation was successful
    if (!D || !rhs || !S || !cj || !lower || !main || !upper || !c_new)
    {
        fprintf(stderr, "Memory allocation failed!\n");
        exit(1); // Exit if memory allocation fails
    }

    gsl_matrix_scale(A, alpha);

    // Constructing (1+gamma)Id = I1

    gsl_matrix_scale(I, 1 + gamma);

    // Construct diagonal matrix D
    create_diagonal_matrix(D, total_cells, n_xslots);
    gsl_matrix_scale(D, b);

    // Set source term vector S
    gsl_vector_set_all(S, source_oxygen * dt);

    // Sum of all terms for rhs: [(1+gamma)I + alpha A + diag(nj) beta] * c_j
    gsl_matrix_memcpy(rhs, A);
    gsl_matrix_add(rhs, I);
    gsl_matrix_add(rhs, D);

    // Copy oxygen_concentration to cj vector
    for (int i = 0; i < n_xslots; ++i)
    {
        gsl_vector_set(cj, i, oxygen_concentration[i]);
    }

    // Multiply the terms and store in S
    gsl_blas_dgemv(CblasNoTrans, 1.0, rhs, cj, 1.0, S);
    // gsl_blas_dgemv(CblasNoTrans, 1.0, rhs, cj, 1.0, S);

    // printf("dt %e \n", dt);
    //  // Fill the tridiagonal matrix components for the LHS
    tridiag_neumann0(alpha, b, gamma, total_cells, n_xslots, lower, main, upper);

    // Solve the system using tridiagonal solver
    gsl_linalg_solve_tridiag(main, upper, lower, S, c_new);
    //  for (size_t i = 0; i < n_xslots; ++i) {
    //  fprintf(stdout,"c_new at position %ld is %lf", i, gsl_vector_get(c_new, i));

    // }
    // Copy the result back to oxygen_concentration
    for (size_t i = 0; i < n_xslots; ++i)
    {
        oxygen_concentration[i] = gsl_vector_get(c_new, i);
        // fprintf(stdout,"oxygen at position %ld is %e", i, oxygen_concentration[i]);
    }

    gsl_matrix_free(D);
    gsl_matrix_free(rhs);
    gsl_vector_free(S);
    gsl_vector_free(cj);
    gsl_vector_free(lower);
    gsl_vector_free(main);
    gsl_vector_free(upper);
    gsl_vector_free(c_new);
    gsl_matrix_free(A);
    gsl_matrix_free(I);

}; // end EvalPopulation(_targeted)
void GlobalPDE_Handler_Implicit(struct sim_parameters *sim, struct population_params *pop1,
                                struct population_params *pop2,
                                double *density_pop1, double *density_pop2,
                                double *division_threshold, double *division_threshold_pop2,
                                double *oxygen_concentration, double *lambda_pop1, double *lambda_pop2)
{

    double DeltaT; // refined time step
    double peak_density_of_cells;
    double stiff_consumption;
    double alpha_n;
    double alpha_c;
    double alpha_m;
    double b_c;
    double b_n;
    double b_m;
    double d_m;
    double gamma_c;
    double gamma_n;
    double gamma_m;
    double k_decay;
    double Dc;
    double Dn;
    double Dm;
    long j = 1;
    double TIME_INCREMENT = 1.0;
    double k_consumption;
    long n_xslots;
    double CFL;
    double DeltaX;
    double death_rate_pop2; 

    TIME_INCREMENT = (sim->Delta_t_hat); // Time interval to advance in this call (dimensionless)
    k_consumption = (sim->k_consumption_hat);
    n_xslots = (sim->n_xslots);
    CFL = (sim->CFL_number);
    Dc = (sim->diff_coefs_oxygen_hat);
    Dn = (pop1->diff_coef_pop_hat);
    Dm = (pop2->diff_coef_pop_hat);
    // printf("diff coef pop2 hat %lf\n", Dm); 
    DeltaX = (sim->Delta_x_hat);
    k_decay = (sim->k_decay_hat);
    death_rate_pop2 = (pop2->death_rate_hat); 
    /////////////
    // Refine time step according to stability considerations
    peak_density_of_cells = GetMax(density_pop1, n_xslots);
    stiff_consumption = 0.5 / (1.0 + k_consumption * peak_density_of_cells);
    // we hope that during our time window "peak_number_of_cells" will not double, despite how fast it changes through
    // DeltaT=min(TIME_INCREMENT,min(CFL,stiff_consumption));
    DeltaT = (sim->Delta_t_hat);
    alpha_n = (Dn * DeltaT) / 2; //*(DeltaX*DeltaX); // we dont include the dx^2 in the denominator bc the adimensionalization
    alpha_c = (Dc * DeltaT) / 2; //*(DeltaX*DeltaX);
    b_n = DeltaT / 2;
    b_c = -(k_consumption * DeltaT / 2);
    gamma_n = 0;
    gamma_c = -(k_decay * DeltaT / 2);
    // b_m = -(death_rate_pop2* DeltaT / 2); //CHANGE 11 dic for competition 
    b_m =  DeltaT / 2; 
    alpha_m = (Dm * DeltaT) / 2;
    // gamma_m =-(DeltaT / 2); // CHANGE 11 dec
    gamma_m = 0; //CHANGE 11 dec
    d_m = DeltaT / 2;
    double *lambda_max;
    // printf("\n==============================\n");
    // printf("🔍 LOCAL PARAMETERS (before stability check)\n");
    // printf("==============================\n");
    // printf("TIME_INCREMENT (Δt̂)        = %.6e\n", TIME_INCREMENT);
    // printf("k_consumption_hat           = %.6e\n", k_consumption);
    // printf("k_decay_hat                 = %.6e\n", k_decay);
    // printf("n_xslots                    = %ld\n", n_xslots);
    // printf("CFL_number                  = %.6e\n", CFL);
    // printf("Δx̂ (DeltaX)                 = %.6e\n", DeltaX);
    // printf("Dc (oxygen diff ratio)      = %.6e\n", Dc);
    // printf("Dn (pop1 diff coef eff)     = %.6e\n", Dn);
    // printf("Dm (pop2 diff coef eff)     = %.6e\n", Dm);
    // printf("==============================\n\n");
    // printf("🔧 STABILITY CONTROL\n");
    // printf("Peak cell density           = %.6e\n", peak_density_of_cells);
    // printf("Stiff consumption parameter  = %.6e\n", stiff_consumption);
    // printf("Chosen ΔT (dimensionless)    = %.6e\n", DeltaT);
    // printf("==============================\n\n");
    // printf("⚙️  COEFFICIENTS (numerical scheme)\n");
    // printf("alpha_n = %.6e\n", alpha_n);
    // printf("alpha_c = %.6e\n", alpha_c);
    // printf("alpha_m = %.6e\n", alpha_m);
    // printf("b_n     = %.6e\n", b_n);
    // printf("b_c     = %.6e\n", b_c);
    // printf("b_m     = %.6e\n", b_m);
    // printf("gamma_n = %.6e\n", gamma_n);
    // printf("gamma_c = %.6e\n", gamma_c);
    // printf("gamma_m = %.6e\n", gamma_m);
    // printf("d_m     = %.6e\n", d_m);
    // printf("==============================\n\n");
    //////////////////////////////////
    // Perform temporal iteration
    // Create the sub-iteration structure (on each such step we perform Euler marching)
    while (j * DeltaT < TIME_INCREMENT)
    {
        // printf("1 %lf \n", density_of_individuals[0]);

        EvalPop_CN(sim, pop1, DeltaT, density_pop1,
                   division_threshold, lambda_pop1, alpha_n, b_n, gamma_n, oxygen_concentration);
        // printf("POPULATION INSIDE SOLVER %lf\n", density_pop1[0]);
        // update population n (sensitive to therapy)
        // EvalDamagedPop_Euler(sim, pop1, pop2, DeltaT, density_pop1, density_pop2, division_threshold, division_threshold_pop2,
                            //  lambda_pop1, lambda_pop2, lambda_max, alpha_m, b_m, gamma_m, d_m, oxygen_concentration); // Update resistant cells (they end up being damaged by therapy, not killed)
        // EvalDamagedPop_CN(sim, pop1, pop2, DeltaT, density_pop1, density_pop2, division_threshold, division_threshold_pop2, lambda_pop1,
        //      lambda_pop2, lambda_max, alpha_m, b_m, gamma_m, d_m, oxygen_concentration); 
        
        EvalPop_CN(sim, pop2, DeltaT, density_pop2,
                   division_threshold_pop2, lambda_pop2, alpha_m, b_m, gamma_n, oxygen_concentration);
        EvalOxy_CN(sim, DeltaT, density_pop1, density_pop2,
                   oxygen_concentration, alpha_c, b_c, gamma_c);

        Compute_division_threshold(sim, pop1, division_threshold, oxygen_concentration, n_xslots - 1);
        // Compute_division_threshold(sim, pop2, division_threshold_pop2, oxygen_concentration, n_xslots - 1);

        j++;

    }; // end while intermediate time steps

    // last thrust until we meet TIME_INCREMENT =1 (internal uds) exactly:
    // DeltaT=TIME_INCREMENT-(j-1)*DeltaT;
    DeltaT = (sim->Delta_t_hat);

    EvalPop_CN(sim, pop1, DeltaT, density_pop1,
               division_threshold, lambda_pop1, alpha_n, b_n, gamma_n, oxygen_concentration);
    //  printf("evaluating second population\n"); 
    //  printf("lambbda %lf\n", lambda_pop2[0]); 
    //  printf("lambbda %lf\n", lambda_pop2[0]); 
    //  printf("lambb_mbda %lf\n", b_m); 
    //  printf("alpha m %lf\n", alpha_m); 
    //  printf("gamma m %lf\n", gamma_m); 
    //  printf("oxy  %lf\n", oxygen_concentration[0]); 


        EvalPop_CN(sim, pop2, DeltaT, density_pop2,
                   division_threshold_pop2, lambda_pop2, alpha_m, b_m, gamma_n, oxygen_concentration);
       
    // printf("POPULATION INSIDE SOLVER %lf\n", density_pop1[0]);
    // EvalPopulation(sim, pop1, density_pop1,density_pop1, division_threshold); 

//    EvalDamagedPop_Euler(sim, pop1, pop2, DeltaT, density_pop1, density_pop2, division_threshold, division_threshold_pop2,
//                              lambda_pop1, lambda_pop2, lambda_max, alpha_m, b_m, gamma_m, d_m, oxygen_concentration); /// Update resistant cells (they end up being damaged by therapy, not killed)
//     //                                                                                                               // printf("after eval damaged pop %lf \n", density_of_individuals[0]);
    //  EvalDamagedPop_CN(sim, pop1, pop2, DeltaT, density_pop1, density_pop2, division_threshold, division_threshold_pop2, lambda_pop1,
    //          lambda_pop2, lambda_max, alpha_m, b_m, gamma_m, d_m, oxygen_concentration); 
    EvalOxy_CN(sim, DeltaT, density_pop1, density_pop2,
               oxygen_concentration, alpha_c, b_c, gamma_c);
    //    printf("oxy  %lf \n", oxygen_concentration[0]);
 
    Compute_division_threshold(sim, pop1, division_threshold, oxygen_concentration, n_xslots - 1);
    // Compute_division_threshold(sim, pop2, division_threshold_pop2, oxygen_concentration, n_xslots - 1);

}; // end GlobalPDE_Handler
