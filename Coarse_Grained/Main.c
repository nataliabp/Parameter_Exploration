

// One spatial dimension integrating through age structure

#include "Header.h"

int main(int argc, char **argv)
{
    FILE *INITIAL_POPULATION_1;
    FILE *INITIAL_OXYGEN;
    FILE *INITIAL_POPULATION_2;
    FILE *SIM_DATA;
    FILE *POPULATION;
    FILE *PARAMETERS;
    FILE *PARAMETERS_2;
    FILE *OUTPUT_DATA;
    FILE *MESSAGES;
    FILE *SIMULATION_TIME;
    FILE *LAMBDA;
    FILE *THERAPY_STATUS;

    long i, x_slot, n_xslots = 0, n_tumour = 0; // counters and tracers

    long n_files = N_OUTPUTS;
    double sampling_time_window = 0.0;
    long counter = 1;

    double *density_population_1; // Internal units
    double *density_population_2;
    double *oxygen_concentration;    // Internal units
    double *pop1_SI;                 // SI units
    double *oxygen_concentration_SI; // SI units
    double *pop2_SI;                 // SI units
    struct sim_parameters simulation;
    struct population_params pop1, pop2;
    double *lambda_pop1; // Lambda for tumour sensitive cells (that will be killed)
    double *lambda_pop2; // Lambda for resistant cells (that will be damaged)
    double *lambda_max;  // Lambda for sensitive cells in case of no therapy (Fs = 1)

    double t = 0.0;     // SI units
    double tstop = 0.0; // SI units
    int output_iter = 0;

    double Delta_x, Delta_t; // Dimensional quantities (slot size, suggested time increment)
    double pop2_eq = 1;
    double pop1_eq = 1.0;
    double c_eq_theoretical;
    // double c_eq_tumour = 1;

    double *division_threshold; // threshold parameter at birth rates
    double *division_threshold_pop2;
    double total_number_of_cells; // overall number of cells in the system

    /**/
    char output_path1[200] = "OutputValuesPopulation";
    char output_path_tumour[200] = "OutputValuesTumour";
    char output_path2[200] = "OutputValuesOxygen";
    char output_path_lambda[200] = "lambda";
    char usertag[100] = "";
    char label1[200] = "OutputValuesPopulation";
    char label2[200] = "OutputValuesOxygen";
    char label_tumour[200] = "OutputValuesTumour";
    char label3[200] = "messages";
    char label4[200] = "total_population_vs_time";
    char create_folder[300] = "mkdir ";
    char label_simulation_time[200] = "simulation_time.txt";
    char label_lambda[200] = "lambda";
    /************************/

    /*****************/
    // OPENING FILES

    if (argc != 8)
    {
        printf("Error, incorrect argument number\n");
        printf("Use as: \n exec_name  \n initial_population_file \n initial_oxygen_file \n population_parameters_file \n population2_params_file \n simulation_parameters_file \n output_files_tag \n");
        return (1);
    };

    if ((INITIAL_POPULATION_1 = fopen(argv[1], "rt")) == NULL)
    {
        printf("Error: initial_population_file could not be opened \n");
        return (1);
    };
    if ((INITIAL_POPULATION_2 = fopen(argv[6], "rt")) == NULL)
    {
        printf("Error: INITIAL_POPULATION_2_file could not be opened \n");
        return (1);
    };

    if ((INITIAL_OXYGEN = fopen(argv[2], "rt")) == NULL)
    {
        printf("Error: initial_oxygen_file could not be opened \n");
        return (1);
    };

    if ((PARAMETERS = fopen(argv[3], "rt")) == NULL)
    {
        printf("Error: population_parameters_file could not be opened \n");
        return (1);
    };
    if ((PARAMETERS_2 = fopen(argv[4], "rt")) == NULL)
    {
        printf("Error: population2_parameters_file could not be opened \n");
        return (1);
    };

    if ((SIM_DATA = fopen(argv[5], "rt")) == NULL)
    {
        printf("Error: simulation_parameters_file could not be opened \n");
        return (1);
    };

    strcpy(usertag, argv[7]);
    strcat(label4, usertag);

    if ((POPULATION = fopen(label4, "w")) == NULL)
    {
        printf("Error: output_population_file could not be opened \n");
        return (1);
    };

    if ((SIMULATION_TIME = fopen(label_simulation_time, "w")) == NULL)
    {
        printf("Error: SIMULATION TIME FILE could not be opened \n");
        return (1);
    };
    if ((THERAPY_STATUS = fopen("therapy_status.txt", "w")) == NULL)
    {
        printf("Error: therapy status file could not be opened \n");
        return (1);
    };
    fprintf(THERAPY_STATUS, "#Time(s)\tTherapyStatus(0=No,1=Yes)\n");

    /*********************/
    // GATHERING ADDITIONAL INITIAL INFORMATION AND INITIALIZING
    // Read population
    n_xslots = Read_Init_Space(INITIAL_POPULATION_1, &density_population_1);
    n_tumour = Read_Init_Space_tumour(INITIAL_POPULATION_2, &density_population_2);
    // Read oxygen
    if (n_xslots != Read_Init_Space_Oxygen(INITIAL_OXYGEN, &oxygen_concentration))
    {
        fprintf(stderr, "Mismatched number of spatial cells, aborting execution\n");
        exit(1);
    };

    // define auxiliar vectors
    if ((pop1_SI = (double *)malloc(n_xslots * sizeof(double))) == NULL)
    {
        fprintf(stderr, "Error, memory could not be assigned \n");
        exit(1);
    };
    if ((oxygen_concentration_SI = (double *)malloc(n_xslots * sizeof(double))) == NULL)
    {
        fprintf(stderr, "Error, memory could not be assigned \n");
        exit(1);
    };
    if ((pop2_SI = (double *)malloc(n_xslots * sizeof(double))) == NULL)
    {
        fprintf(stderr, "Error, memory could not be assigned \n");
        exit(1);
    };

    if ((lambda_pop1 = (double *)malloc(n_xslots * sizeof(double))) == NULL)
    {
        fprintf(stderr, "Error, memory could not be assigned \n");
        exit(1);
    };
    if ((lambda_pop2 = (double *)malloc(n_xslots * sizeof(double))) == NULL)
    {
        fprintf(stderr, "Error, memory could not be assigned \n");
        exit(1);
    };
    if ((lambda_max = (double *)malloc(n_xslots * sizeof(double))) == NULL)
    {
        fprintf(stderr, "Error, memory could not be assigned \n");
        exit(1);
    };

    // Read population parameters
    Read_params_population(&pop1,
                           PARAMETERS);

    // for the moment same parameters for both populations
    // the only difference is in a minus

    Read_params_population(&pop2,
                           PARAMETERS_2);

    // Read parameters (simulation infos)
    Read_params_sim(&simulation,
                    SIM_DATA);

    tstop = DAY_SEC * simulation.tStop;
    tstop = tstop; // pop1.tau_p;
    int n_steps = 10000;
    printf("t stop  %lf \n", tstop);
    // rewind(SIM_DATA);
    // fclose(SIM_DATA);
    simulation.n_xslots = n_xslots;
    // Delta_t = simulation.delta_t;
    // Delta_x = simulation.delta_x;
    n_files = simulation.n_files;
    sampling_time_window = tstop / n_files;

    /*******************/
    // PRINTING SIMULATION INFOS

    // create "messages" (plus user tag)
    strcat(label3, usertag);
    if ((MESSAGES = fopen(label3, "w")) == NULL)
    { // Master output file
        printf("Error: output messages file could not be created \n");
        return (1);
    };
    double ccr = (typical_oxy * severe_hypoxia) * (c_cr(simulation.p6_over_p3) / c_cr(1));
    printf(" c cr %lf\n", ccr);

    // Calculo de euilibrios de c y n para la antigua adimensionalizacion
    Compute_equilibria(&simulation, &pop1, pop1_eq, c_eq_theoretical); // En el sistema de unidades primitivo
    // pop1.n_eq = pop1_eq;
    // simulation.c_eq = c_eq;
    Compute_equilibria(&simulation, &pop2, pop2_eq, c_eq_theoretical); // En el sistema de unidades primitivo

    // pop1_eq = simulation.k_decay/simulation.k_consumption;
    // pop2_eq = 1.0;
    // c_eq =simulation.source_oxygen/simulation.k_decay;
    printf(" c eq theoretical %lf\n", c_eq_theoretical);
    // pop1.n_eq = pop1_eq;
    // simulation.c_eq = c_eq;
    // pop2.n_eq = pop2_eq;

    Rescale_parameters(&simulation, &pop2, ccr);
    Rescale_parameters(&simulation, &pop1, ccr);

    fprintf(MESSAGES, "#population1 equilibria=%lf M X^-1\n", pop1.n_eq);
    fprintf(MESSAGES, "#population2 equilibria=%lf M X^-1\n", pop2.n_eq);
    fprintf(MESSAGES, "#oxygen equilibria=%lf M X^-1\n", simulation.c_eq);

    fprintf(MESSAGES, "#Diff coeff pop hat=%lf M X^-1\n", pop1.diff_coef_pop_hat);
    fprintf(MESSAGES, "#Lengthscale=%lf M X^-1\n", simulation.typical_lengthscale);
    fprintf(MESSAGES, "#Delta x hat=%lf M X^-1\n", simulation.Delta_x_hat);
    fprintf(MESSAGES, "#Delta t hat=%lf M X^-1\n", simulation.Delta_t_hat);
    fprintf(MESSAGES, "# N lengthscales=%lf M X^-1\n", N_LENGTHSCALES);
    fprintf(MESSAGES, "# N subcycles=%lf M X^-1\n", N_SUB_CYCLES);
    fprintf(MESSAGES, "# N cycles=%d M X^-1\n", N_CYCLES);

    // printf("pop 1 equlibria is %lf", pop1_eq);
    // printf("pop 2 equlibria is %lf", pop2_eq);
    // // printf("oxy equlibria is %lf", c_eq);

    // fprintf(MESSAGES, "We change the equilibria to adapt the code\n");
    // fprintf(MESSAGES, "#population1 equilibria=%lf M X^-1\n", pop1.n_eq);
    // fprintf(MESSAGES, "#population2 equilibria=%lf M X^-1\n", pop2.n_eq);
    // fprintf(MESSAGES, "#oxygen equilibria=%lf M X^-1\n", simulation.c_eq);

    Write_Debug_Info(MESSAGES,
                     argv[0], argv[1], argv[2],
                     "pars_pop_1.ini", "pars_pop_2.ini",
                     "pars_sim.ini",
                     &simulation, &pop1, &pop2);

    fprintf(MESSAGES, "#Total time in seconds=%lf \n", tstop);
    // create "OutputValuesPopulation" and "OutputValuesOxygen" (plus user tag)
    strcat(label1, usertag);
    strcat(label2, usertag);
    strcat(label_lambda, usertag);
    strcat(label_tumour, usertag);
    strcat(create_folder, label1);
    // (void) system(create_folder);
    int ret = system(create_folder);
    if (ret != 0)
    {
        fprintf(stderr, "Warning: failed to create folder with command '%s'\n", create_folder);
    }
    strcpy(create_folder, "mkdir ");
    strcat(create_folder, label2);
    // (void) system(create_folder);
    int ret1 = system(create_folder);
    if (ret1 != 0)
    {
        fprintf(stderr, "Warning: failed to create folder with command '%s'\n", create_folder);
    }
    strcpy(create_folder, "mkdir ");
    strcat(create_folder, label_lambda);
    // (void) system(create_folder)
    int ret2 = system(create_folder);
    if (ret2 != 0)
    {
        fprintf(stderr, "Warning: failed to create folder with command '%s'\n", create_folder);
    };
    strcpy(create_folder, "mkdir ");
    strcat(create_folder, label_tumour);
    // (void) system(create_folder);
    int ret3 = system(create_folder);
    if (ret3 != 0)
    {
        fprintf(stderr, "Warning: failed to create folder with command '%s'\n", create_folder);
    }

    strcat(label_lambda, "/Out"); // Final label for population folder
    strcpy(output_path_lambda, label_lambda);
    // Printing cell concentration regardless of their age
    strcat(label1, "/Out"); // Final label for population folder
    strcpy(output_path1, label1);
    // Adimensionalizing the population:
    //  Save the number of individuals
    // for (i = 0; i < n_xslots;i++){
    //            pop1_SI[i]=density_population_1[i];
    //    };
    // Print_Vector(OUTPUT_DATA,output_path1,output_iter,n_xslots,pop1_SI);
    
    printf(" eq before normalising %lf\n", pop1.n_eq);
    if (simulation.number_of_populations==2)
    {
        /* code */
    
    for (i = 0; i < n_xslots; i++)
    {
        // density_population_1[i] = density_population_1[i] / pop1.n_eq;
        if (i > 10)
        {
            density_population_1[i] = 20.09;
        }
        else
        {
            density_population_1[i] = 0.0;
        }
    };
    } else{


for (i = 0; i < n_xslots; i++)
    {
        // density_population_1[i] = density_population_1[i] / pop1.n_eq;
        if (i <10)
        {
            density_population_1[i] = 20.09;
        }
        else
        {
            density_population_1[i] = 0.0;
        }
    };

    } 
    // Initialize_population_gaussian(density_population_1, n_xslots); 
    Print_Vector(OUTPUT_DATA, output_path1, output_iter, n_xslots, density_population_1);

    printf("density at start %lf\n", density_population_1[0]);
    // Printing oxygen spatial distribution
    strcat(label2, "/Out"); // Final label for oxygen folder
    strcpy(output_path2, label2);
    // Adimensionalizing the oxygen:
    printf("oxygen concentration before normalising is %lf\n", oxygen_concentration[0]);

    for (i = 0; i < n_xslots; i++)
    {
        // oxygen_concentration[i] = oxygen_concentration[i] / simulation.c_eq;

         if (i < 10) {
        oxygen_concentration[i] =1.0; //0.053247;
    } else { 
        oxygen_concentration[i] = 1.0;
    }
    };
    double hhhhh = atan(1.0);
    printf("hjh %lf \n", hhhhh); 
    printf("oxy new eq %lf\n", simulation.c_eq);
    Print_Vector(OUTPUT_DATA, output_path2, output_iter, n_xslots, oxygen_concentration);
    printf("oxygen concentration after normalising is %lf\n", oxygen_concentration[0]);
    strcat(label_tumour, "/Out"); // Final label for oxygen folder
    strcpy(output_path_tumour, label_tumour);
    // Adimensionalizing the oxygen:
    if (simulation.number_of_populations ==2)
    {
       
   
    
    for (i = 0; i < n_xslots; i++)
    {
        // pop2_SI[i] = density_population_2[i] / 1.0;
         if (i < 10)
        {
            density_population_2[i] = 20.09;
        }
        else
        {
            density_population_2[i] = 0.0;
        }
    }; }
    else{


        density_population_2[i] = 0.0;



    }
    Print_Vector(OUTPUT_DATA, output_path_tumour, output_iter, n_xslots, density_population_2);

    // computing and printing total number of cells
    // DOUBLE CHECK THIS
    total_number_of_cells = 0.0;
    for (x_slot = 0; x_slot < n_xslots; x_slot++)
    {
        total_number_of_cells = total_number_of_cells + density_population_1[x_slot] * pop1_eq * Delta_x;
    };
    fprintf(POPULATION, "%lf %lf \n", t, total_number_of_cells);

    /*******************************/
    // INITIALIZING DIVISION RATES

    // book division_threshold
    if ((division_threshold = (double *)malloc(sizeof(double) * n_xslots)) == NULL)
    {
        fprintf(stderr, "Error, memory could not be assigned \n");
        exit(1);
    };
    if ((division_threshold_pop2 = (double *)malloc(sizeof(double) * n_xslots)) == NULL)
    {
        fprintf(stderr, "Error, memory could not be assigned \n");
        exit(1);
    };

    Compute_division_threshold(&simulation, &pop1,
                               division_threshold,
                               oxygen_concentration,
                               n_xslots - 1);
                         Compute_division_threshold(&simulation, &pop2,
                               division_threshold_pop2,
                               oxygen_concentration,
                               n_xslots - 1);
    printf("death rate%lf\n", pop1.death_rate);
    printf("death rate%lf\n", pop1.tau_p);
    printf("death rate%lf\n", simulation.survival_fraction);
    simulation.survival_fraction = 1.0;
    for (int i = 0; i < n_xslots; i++)
    {
        lambda_pop1[i] = Get_Eigenvalue(division_threshold, i, pop1.death_rate, pop1.tau_p, simulation.survival_rate);
        // lambda_pop1[i] = Get_Eigenvalue_ArcTan(oxygen_concentration[x_slot], simulation, pop);
        // printf("lambda effective %.15lf\n", lambda_pop1[i]);
        // printf("division effective %.15lf\n", division_threshold[i]);
    }
    for (int i = 0; i < n_xslots; i++)
    {
        lambda_pop2[i] = Get_Eigenvalue(division_threshold_pop2, i, pop2.death_rate, pop2.tau_p, simulation.survival_rate);
        // lambda_pop2[i] = Get_Eigenvalue_ArcTan(oxygen_concentration[x_slot], simulation, pop2);

        // printf("lambda effective pop2%.15lf\n", lambda_pop2[i]);
        // printf("division effective pop2%.15lf\n", division_threshold_pop2[i]);
    }
    printf("division threshold %lf\n", division_threshold[-1]);
    // Compute_division_threshold(&simulation, &pop2,
    //                            division_threshold_pop2,
    //                            oxygen_concentration,
    //                            n_xslots - 1);

    double therapy_interval = simulation.therapy_interval * DAY_SEC / pop1.tau_p;
    double therapy_duration = simulation.therapy_duration * HOUR_SEC / pop1.tau_p;
    double therapy_dose = simulation.therapy_dose;
    gsl_matrix *therapy_calendar = Therapy_Intervals(tstop, therapy_duration,
                                                     therapy_interval);
    size_t n_intervals = therapy_calendar->size1;
    // Guardar información de terapia
    FILE *THERAPY_INFO;
    THERAPY_INFO = fopen("Therapy_info.txt", "w");
    if (THERAPY_INFO == NULL)
    {
        fprintf(stderr, "Error: no se pudo abrir therapy_info.txt para escribir\n");
        exit(1);
    }
    fprintf(THERAPY_INFO, "# Total time in days %f \n", simulation.tStop);
    fprintf(THERAPY_INFO, "# Total time in seconds %f \n", tstop);

    // Escribir cabecera
    fprintf(THERAPY_INFO, "# Therapy interval in days %f \n", simulation.therapy_interval);
    fprintf(THERAPY_INFO, "# Therapy duration in hours %f \n", simulation.therapy_duration);

    fprintf(THERAPY_INFO, "# Therapy interval in seconds %f \n", therapy_interval);
    fprintf(THERAPY_INFO, "# Therapy duration in seconds %f \n", therapy_duration);

    fprintf(THERAPY_INFO, "# Therapy dose (survival fraction) %lf \n", therapy_dose);
    fprintf(THERAPY_INFO, "# Intervalo de terapia (inicio - fin) y duración:\n");
    fprintf(THERAPY_INFO, "# Total de dosis: %ld\n", n_intervals);
    // Escribir cada intervalo
    for (size_t i = 0; i < n_intervals; i++)
    {
        double start = gsl_matrix_get(therapy_calendar, i, 0);
        double end = gsl_matrix_get(therapy_calendar, i, 1);
        double duration = end - start;
        fprintf(THERAPY_INFO, "Dosis %zu: inicio = %.2f, fin = %.2f, duración = %.2f\n", i + 1, start, end, duration);
    }
    fclose(THERAPY_INFO);

    // MAIN LOOP
    clock_t start_time, end_time;
    double total_time;
    start_time = clock(); // Start the clock
    int h = 0;
    printf("delta t hat is %lf", simulation.Delta_t_hat);
    printf("delta x is %lf", simulation.delta_x);

    printf("delta x hat is %lf", simulation.Delta_x_hat);
    printf("characteristic length is %lf", simulation.typical_lengthscale);
    printf("taup is %f \n", pop1.tau_p);
    Delta_t = pop1.tau_p * simulation.Delta_t_hat;
    Delta_x = simulation.typical_lengthscale * simulation.Delta_x_hat;
    double natalia = 0.0;
    // while (t < tstop)
    printf("epsilon is %lf\n", 1 / (simulation.k_decay * pop1.tau_p));
    while (t < simulation.n_cycles)
    {
        h++;

        int therapy = Is_in_therapy(t, therapy_calendar);

        if (therapy == 1)
        {
            simulation.survival_rate = therapy_dose;
        }
        else
        {
            simulation.survival_rate = 1.0;
        }

        GlobalPDE_Handler_Implicit(&simulation, &pop1, &pop2,
                                   density_population_1, density_population_2,
                                   division_threshold, division_threshold_pop2,
                                   oxygen_concentration, lambda_pop1, lambda_pop2);
        // printf("########## INSIDE MAIN LOOP \n");
        // printf("density 1 %lf \n", density_population_1[0]);
        // printf("density 2 %lf \n", density_population_2[0]);
        // printf("oxygen %lf \n", oxygen_concentration[0]);

        // recompute division_threshold
        Compute_division_threshold(&simulation, &pop1,
                                   division_threshold,
                                   oxygen_concentration,
                                   n_xslots - 1);
        // printf("div thresh 1 %lf \n", division_threshold[0]);

        Compute_division_threshold(&simulation, &pop2,
                                   division_threshold_pop2,
                                   oxygen_concentration,
                                   n_xslots - 1);
        // printf("div tresh 2 %lf \n", division_threshold_pop2[0]);

        if (t + simulation.Delta_t_hat >= (counter * 50 * N_SUB_CYCLES) * simulation.Delta_t_hat)
        // if (natalia==0.0)

        { // control in dimensional time (seconds)
            printf("hola %lf\n", counter * N_SUB_CYCLES);
            fprintf(THERAPY_STATUS, "%.8f\t%d\n", t, therapy);
            // Printing spatial distribution of cells
            strcpy(output_path1, label1);
            for (i = 0; i < n_xslots; i++)
            {
                pop1_SI[i] = density_population_1[i]; //* pop1.n_eq;
                // fprintf(stdout, "%lf %lf\n", pop1_SI[i],density_population_1[i] );
            };
            Print_Vector(OUTPUT_DATA, output_path1, counter, n_xslots, pop1_SI);
            strcpy(output_path_lambda, label_lambda);

            Print_Vector(LAMBDA, output_path_lambda, counter, n_xslots, lambda_pop1);
            // Printing oxygen spatial distribution
            strcpy(output_path2, label2);
            for (i = 0; i < n_xslots; i++)
            {
                oxygen_concentration_SI[i] = oxygen_concentration[i]; //* (c_eq);
            };
            Print_Vector(OUTPUT_DATA, output_path2, counter, n_xslots, oxygen_concentration_SI);

            // printing total number of cells
            total_number_of_cells = 0.0;
            for (x_slot = 0; x_slot < n_xslots; x_slot++)
            {
                total_number_of_cells = total_number_of_cells + density_population_1[x_slot] * pop1_eq * Delta_x;
            };
            fprintf(POPULATION, "%lf %lf \n", t + simulation.Delta_t_hat, total_number_of_cells);

            fprintf(stdout, "Time mark t=%lf\n", counter * sampling_time_window);
            // This output time is dimensional (measured in seconds, right?)
            // Printing spatial distribution of cells
            strcpy(output_path_tumour, label_tumour);
            for (i = 0; i < n_xslots; i++)
            {
                pop2_SI[i] = density_population_2[i] ;//* pop2_eq;
                // fprintf(stdout, "%lf %lf\n", pop1_SI[i],density_population_1[i] );
            };
            Print_Vector(OUTPUT_DATA, output_path_tumour, counter, n_xslots, pop2_SI);
            counter++; // Not accurate for small simulations???
            printf(" tiempo %lf \n", t);
            printf("DElta t is %lf\n", Delta_t);
        }; // end if printing outputs

        // t = t + Delta_t;
        t = t + simulation.Delta_t_hat;

    }; // end main loop

    end_time = clock();                                                     // Stop the clock
    total_time = ((double)(end_time - start_time)) / CLOCKS_PER_SEC;        // Convert to seconds
    fprintf(MESSAGES, "Total simulation time: %lf seconds\\n", total_time); // Print the result
    fprintf(SIMULATION_TIME, "%f", total_time);
    /***************************************/
    printf("number of iterations is %d \n", h);
    /***************************************/

    // CLOSING FILES AND RETRIEVING MEMORY

    free(density_population_1);
    free(oxygen_concentration);
    free(pop1_SI);
    free(oxygen_concentration_SI);
    free(density_population_2);
    free(pop2_SI);
    free(division_threshold_pop2);
    free(lambda_pop2);
    free(lambda_max);
    free(division_threshold);
    fclose(POPULATION);
    fclose(SIMULATION_TIME);
    free(lambda_pop1);
    fclose(THERAPY_STATUS);
    return (0);

} // end main
