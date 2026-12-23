#ifndef GRID_H
#define GRID_H
#include <complex.h>
#include <stdbool.h>
#define N 12
#define LINES 36
#define LIMIT 200
#define BASE 100.0
#define TOL 1e-8
#define DEG 57.29577951308232
typedef double complex Phasor;
enum {SLACK, PQ, PV};
enum {NEWTON, SEIDEL};
// Injection convention. P and Q in MW and MVAr, v in pu. Slack angle = 0.
typedef struct { int type; double p,q,v; float x,y; } Bus;
typedef struct { int a,b; double r,x; } Branch;
typedef struct { int n,m; Bus bus[N]; Branch line[LINES]; } Grid;
typedef struct {
    Phasor Y[N][N], V[N], S[N], from[LINES], to[LINES], loss;
    double error[LIMIT+1];
    int steps;
    const char *failure; // NULL on convergence
} Result;
Grid example(int id);
void solve(const Grid *g, int method, Result *out);
#endif
