#ifndef AFMPB_CONFIG_H
#define AFMPB_CONFIG_H
#include <stdio.h>
#define AFMPB_PATH_MAX 4096
#define AFMPB_VERSION "1.0.1-cilk"
typedef struct {
    double epsmol, epssol, concentration, temperature, gamma, b, pressure;
    double density, probe;
    int threads, meshfmt, automesh, fmmaccuracy, check_input;
    char input[AFMPB_PATH_MAX], pqr[AFMPB_PATH_MAX], mesh[AFMPB_PATH_MAX];
    char logfile[AFMPB_PATH_MAX], surface[AFMPB_PATH_MAX], reaction[AFMPB_PATH_MAX];
} AFMPBConfig;
/* 0: ready to run, 1: help/version/check completed, -1: input error. */
int AFMPBLoadConfig(int argc, char **argv, AFMPBConfig *cfg);
void AFMPBPrintConfig(FILE *stream, const AFMPBConfig *cfg);
#endif
