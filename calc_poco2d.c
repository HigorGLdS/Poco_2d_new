/* calc_poco2d.c
   Gera density.bin (e opcionalmente phase.bin) para um poço infinito 2D.
   Compilar: gcc calc_poco2d.c -o calc_poco2d -std=c99 -lm
   Uso:
     ./calc_poco2d [out_prefix] [Nx] [Ny] [frames] [dt] [modefile] [save_phase]
   Exemplos:
     ./calc_poco2d density 200 200 400 0.02 modes_example.txt 1
   Saída:
     density.bin  (header + frames*Ny*Nx doubles)
     if save_phase==1 -> phase.bin (same shape, double: phase in radians)
*/

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include <stdint.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef struct {
    int n, m;
    double a_real, a_imag;
} Mode;

static double rand01() { return (double)rand() / (double)RAND_MAX; }

int read_modes_from_file(const char *fname, Mode **modes_out) {
    FILE *f = fopen(fname, "r");
    if (!f) return 0;
    int cap = 32;
    Mode *modes = (Mode*)malloc(sizeof(Mode)*cap);
    int nm = 0;
    while (!feof(f)) {
        int n,m;
        double ar, ai;
        int r = fscanf(f, " %d %d %lf %lf", &n, &m, &ar, &ai);
        if (r == 4) {
            if (nm >= cap) { cap *= 2; modes = (Mode*)realloc(modes, sizeof(Mode)*cap); }
            modes[nm].n = n; modes[nm].m = m; modes[nm].a_real = ar; modes[nm].a_imag = ai;
            nm++;
        } else {
            break;
        }
    }
    fclose(f);
    *modes_out = modes;
    return nm;
}

int main(int argc, char **argv) {
    const char *out_prefix = "density";
    int Nx = 200, Ny = 200, frames = 400;
    double Lx = 1.0, Ly = 1.0;
    double dt = 0.02;
    const char *modefile = NULL;
    int save_phase = 0;

    if (argc >= 2) out_prefix = argv[1];
    if (argc >= 3) Nx = atoi(argv[2]);
    if (argc >= 4) Ny = atoi(argv[3]);
    if (argc >= 5) frames = atoi(argv[4]);
    if (argc >= 6) dt = atof(argv[5]);
    if (argc >= 7) modefile = argv[6];
    if (argc >= 8) save_phase = atoi(argv[7]);

    srand(12345);

    /* default modes if no file provided */
    Mode *modes = NULL;
    int nmodes = 0;
    if (modefile) {
        nmodes = read_modes_from_file(modefile, &modes);
        if (nmodes <= 0) { fprintf(stderr, "Warning: could not read modes from %s\n", modefile); nmodes = 0; }
    }
    if (nmodes == 0) {
        nmodes = 3;
        modes = (Mode*)malloc(sizeof(Mode)*nmodes);
        modes[0].n=1; modes[0].m=1; modes[0].a_real=1.0; modes[0].a_imag=0.0;
        modes[1].n=2; modes[1].m=1; modes[1].a_real=0.6; modes[1].a_imag=0.4;
        modes[2].n=1; modes[2].m=2; modes[2].a_real=0.4; modes[2].a_imag=-0.3;
    }

    /* prepare output files */
    char densname[512], phname[512];
    snprintf(densname, sizeof(densname), "%s.bin", out_prefix);
    snprintf(phname, sizeof(phname), "%s_phase.bin", out_prefix);

    FILE *fd = fopen(densname, "wb");
    if (!fd) { perror("fopen density"); return 1; }

    FILE *fp = NULL;
    if (save_phase) {
        fp = fopen(phname, "wb");
        if (!fp) { perror("fopen phase"); save_phase = 0; }
    }

    /* write header */
    int32_t Nx32 = Nx, Ny32 = Ny, frames32 = frames;
    fwrite(&Nx32, sizeof(int32_t), 1, fd);
    fwrite(&Ny32, sizeof(int32_t), 1, fd);
    fwrite(&frames32, sizeof(int32_t), 1, fd);
    double x0=0.0, x1=Lx, y0=0.0, y1=Ly;
    fwrite(&x0, sizeof(double), 1, fd);
    fwrite(&x1, sizeof(double), 1, fd);
    fwrite(&y0, sizeof(double), 1, fd);
    fwrite(&y1, sizeof(double), 1, fd);
    fwrite(&dt, sizeof(double), 1, fd);

    if (save_phase) {
        fwrite(&Nx32, sizeof(int32_t), 1, fp);
        fwrite(&Ny32, sizeof(int32_t), 1, fp);
        fwrite(&frames32, sizeof(int32_t), 1, fp);
        fwrite(&x0, sizeof(double), 1, fp);
        fwrite(&x1, sizeof(double), 1, fp);
        fwrite(&y0, sizeof(double), 1, fp);
        fwrite(&y1, sizeof(double), 1, fp);
        fwrite(&dt, sizeof(double), 1, fp);
    }

    /* grid centers */
    double *xs = (double*)malloc(sizeof(double)*Nx);
    double *ys = (double*)malloc(sizeof(double)*Ny);
    for (int i=0;i<Nx;i++) xs[i] = (i+0.5)*Lx / Nx;
    for (int j=0;j<Ny;j++) ys[j] = (j+0.5)*Ly / Ny;

    /* precompute spatial phi for each mode */
    double **phi = (double**)malloc(sizeof(double*)*nmodes);
    for (int k=0;k<nmodes;k++) {
        phi[k] = (double*)malloc(sizeof(double)*Nx*Ny);
        int n = modes[k].n;
        int m = modes[k].m;
        double norm = sqrt(2.0/Lx)*sqrt(2.0/Ly);
        for (int j=0;j<Ny;j++) for (int i=0;i<Nx;i++) {
            phi[k][j*Nx + i] = norm * sin(n*M_PI*xs[i]/Lx) * sin(m*M_PI*ys[j]/Ly);
        }
    }

    /* energies */
    double *E = (double*)malloc(sizeof(double)*nmodes);
    for (int k=0;k<nmodes;k++) {
        int n = modes[k].n; int m = modes[k].m;
        E[k] = (M_PI*M_PI/2.0) * ( (double)(n*n)/(Lx*Lx) + (double)(m*m)/(Ly*Ly) ); /* hbar=1,m=1 */
    }

    /* amplitudes complex */
    double complex *amp = (double complex*)malloc(sizeof(double complex)*nmodes);
    for (int k=0;k<nmodes;k++) amp[k] = modes[k].a_real + I * modes[k].a_imag;

    double *dens = (double*)malloc(sizeof(double)*Nx*Ny);
    double *phase = NULL;
    if (save_phase) phase = (double*)malloc(sizeof(double)*Nx*Ny);

    for (int tstep=0;tstep<frames;tstep++) {
        double t = tstep * dt;
        for (int idx=0; idx<Nx*Ny; idx++) {
            double complex psi = 0.0 + 0.0*I;
            for (int k=0;k<nmodes;k++) {
                double complex ph = cexp(-I * E[k] * t);
                psi += amp[k] * phi[k][idx] * ph;
            }
            double densv = creal(conj(psi) * psi);
            dens[idx] = densv;
            if (save_phase) phase[idx] = carg(psi); /* phase in radians */
        }
        /* normalize density */
        double sum = 0.0;
        for (int i=0;i<Nx*Ny;i++) sum += dens[i];
        if (sum > 0) {
            double area = (Lx*Ly)/(Nx*Ny);
            double normf = 1.0 / (sum * area + 1e-20);
            for (int i=0;i<Nx*Ny;i++) dens[i] *= normf;
        }
        fwrite(dens, sizeof(double), Nx*Ny, fd);
        if (save_phase) fwrite(phase, sizeof(double), Nx*Ny, fp);
    }

    /* cleanup */
    for (int k=0;k<nmodes;k++) free(phi[k]);
    free(phi); free(xs); free(ys); free(E); free(amp); free(dens);
    if (phase) free(phase);
    fclose(fd);
    if (fp) fclose(fp);

    printf("Wrote %s (%d x %d x %d frames), dt=%g. save_phase=%d\n", densname, Nx, Ny, frames, dt, save_phase);
    return 0;
}