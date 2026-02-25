

#include "Header.h"





//SUBROUTINES


long Read_Init_Space(
                    FILE *DATA_FILE, 
                    double **pinitial_population
                    ){

    int c;
    long i, nlines=0;
    
    //Compute number of spatial slots
    while((c=getc(DATA_FILE))!=EOF){if(c=='\n'){nlines++;};};
    nlines++; //We do not jump from last line
    rewind(DATA_FILE);
    
    
    if((*pinitial_population=(double *) malloc(nlines*sizeof(double)))==NULL){
        fprintf(stderr,"Error, memory could not be assigned \n");
        exit(1);
    };
    
    //Read the info
    for(i=0;i<nlines;i++){
        // fscanf(DATA_FILE,"%lf ",*pinitial_population+i);
        if (fscanf(DATA_FILE, "%lf ", *pinitial_population + i) != 1) {
    fprintf(stderr, "Warning: failed to read population value at index %ld\n", i);
}
    };
    
    // fclose(DATA_FILE);
    
    return(nlines);
    
}; //End Read_Init_Space



long Read_Init_Space_tumour(
                    FILE *DATA_FILE, 
                    double **pinitial_population
                    ){

    int c;
    long i, nlines=0;
    
    //Compute number of spatial slots
    while((c=getc(DATA_FILE))!=EOF){if(c=='\n'){nlines++;};};
    nlines++; //We do not jump from last line
    rewind(DATA_FILE);
    
    
    if((*pinitial_population=(double *) malloc(nlines*sizeof(double)))==NULL){
        fprintf(stderr,"Error, memory could not be assigned \n");
        exit(1);
    };
    
    //Read the info
    for(i=0;i<nlines;i++){
        // fscanf(DATA_FILE,"%lf ",*pinitial_population+i);
        if (fscanf(DATA_FILE, "%lf ", *pinitial_population + i) != 1) {
    fprintf(stderr, "Warning: failed to read population value at index %ld\n", i);
}
    };
    
    // fclose(DATA_FILE);
    
    return(nlines);
    
}; //End Read_Init_Space




long Read_Init_Space_Oxygen(
                     FILE *DATA_FILE,
                     double **pinitial_oxygen
                     ){
    
    int c;
    long i, nlines=0;
    
    //Compute number of spatial slots
    while((c=getc(DATA_FILE))!=EOF){if(c=='\n'){nlines++;};};
    nlines++; //We do not jump from last line
    rewind(DATA_FILE);
    
    //book dynamic vectors
    if((*pinitial_oxygen=(double *) malloc(nlines*sizeof(double)))==NULL){
      fprintf(stderr,"Error, memory could not be assigned \n");
        exit(1);
    };
   
    
    //Read the info
    //store initial_oxygen in oxygen_level
    for(i=0;i<nlines;i++){
        // fscanf(DATA_FILE,"%lf",*pinitial_oxygen+i);
        if (fscanf(DATA_FILE, "%lf ", *pinitial_oxygen + i) != 1) {
    fprintf(stderr, "Warning: failed to read population value at index %ld\n", i);
}
    };
    
    fclose(DATA_FILE);
    
    return(nlines);
    
}; //End Read_Init_Space_Oxygen



// void Read_params_population(struct sim_parameters *params,
//                             FILE *PARAMETERS
//                             ){

//     struct sim_parameters *p;

//     p= (struct sim_parameters *) params;
//     fscanf(PARAMETERS,"%lf %lf %lf %lf %lf %lf",
//          &(p->death_rate_hat),&(p->tau_p),&(p->aplus),&(p->p6_over_p3),
//             &(p->diff_coef_pop),&(p->survival_rate));
//     fclose(PARAMETERS);


// }; //End Read_params_population
void Read_params_population(struct population_params *pop, FILE *file)
{
    char line[256], key[128];
    double value;

    while (fgets(line, sizeof(line), file))
    {
        if (line[0] == '#' || strlen(line) < 3)
            continue;

        if (sscanf(line, "%127[^=]=%lf", key, &value) == 2)
        {
            for (char *p = key; *p; p++)
                if (*p == ' ' || *p == '\t')
                    *p = '\0';

            if (strcmp(key, "diffusion") == 0) pop->diff_coef = value;
            else if (strcmp(key, "death_rate") == 0) pop->death_rate = value;
            else if (strcmp(key, "a_minus") == 0) pop->a_minus = value;
            else if (strcmp(key, "tau_p") == 0) pop->tau_p = value;
        }
    }

    fclose(file);
}


void Read_params_sim(struct sim_parameters *sim, FILE *file)
{
    char line[256], key[128];
    double value;

    while (fgets(line, sizeof(line), file))
    {
        // Ignorar comentarios o líneas vacías
        if (line[0] == '#' || strlen(line) < 3)
            continue;

        // Buscar formato clave = valor
        if (sscanf(line, "%127[^=]=%lf", key, &value) == 2)
        {
            // Quitar espacios y tabuladores del nombre de la clave
            for (char *p = key; *p; p++)
                if (*p == ' ' || *p == '\t')
                    *p = '\0';

            // --- Parámetros generales ---
            if (strcmp(key, "T_end") == 0) sim->tStop = value;
            else if (strcmp(key, "N_files") == 0) sim->n_files = (long)value;
            else if (strcmp(key, "delta_x") == 0) sim->delta_x = value;
            else if (strcmp(key, "delta_t") == 0) sim->delta_t = value;
            else if (strcmp(key, "n_xslots") == 0) sim->n_xslots = (long)value;

            // --- Parámetros del oxígeno ---
            else if (strcmp(key, "k_decay") == 0) sim->k_decay = value;
            else if (strcmp(key, "k_consumption") == 0) sim->k_consumption = value;
            else if (strcmp(key, "source_oxygen") == 0) sim->source_oxygen = value;
            else if (strcmp(key, "diff_coef_oxygen") == 0) sim->diff_coef_oxygen = value;
            else if (strcmp(key, "p6_over_p3") == 0) sim->p6_over_p3 = value;

            // --- Terapia ---
            else if (strcmp(key, "therapy_interval") == 0) sim->therapy_interval = value;
            else if (strcmp(key, "therapy_duration") == 0) sim->therapy_duration = value;
            else if (strcmp(key, "fs") == 0) sim->therapy_dose = value;
            else if (strcmp(key, "damaged_fraction") == 0) sim->damaged_fraction = value;
            else if (strcmp(key, "survival_rate") == 0) sim->survival_rate = value;

            else if (strcmp(key, "n_cycles") == 0) sim->n_cycles = value;
            else if (strcmp(key, "n_sub_cycles") == 0) sim->n_sub_cycles = value;
            else if (strcmp(key, "diffusion_ratio") == 0) sim->diffusion_ratio = value;
            else if (strcmp(key, "epsilon") == 0) sim->epsilon = value;
            else if (strcmp(key, "n_lengthscales") == 0) sim->n_lengthscales = value;
            else if (strcmp(key, "n_sub_l") == 0) sim->n_sub_l = value;

            else if (strcmp(key, "number_of_populations") == 0) sim->number_of_populations=value; 

            // --- Otras opciones ---
            // else if (strcmp(key, "n_populations") == 0) sim->n_populations = (int)value;
        }
    }

    fclose(file);
}
