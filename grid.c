#include "grid.h"
#include <math.h>
#include <stddef.h>

Grid example(int id)
{
    Grid g = { .n=3, .m=3,
        .bus={{SLACK,0,0,1,370,102},{PQ,-50,-20,1,150,345},{PQ,-30,-10,1,590,345}},
        .line={{0,1,.02,.08},{0,2,.04,.12},{1,2,.01,.03}} };
    if (id==0) {
        g.n=2; g.m=1;
        g.bus[0].x=140; g.bus[1].x=600;
        g.bus[0].y=g.bus[1].y=210;
    } else if (id==2) {
        g.bus[2]=(Bus){PV,30,0,1.02,590,345};
        g.bus[1].p=-80;
    }
    return g;
}

// Single slack at index 0. Series impedances only, no taps or charging.
static const char *assemble(const Grid *g, Result *s)
{
    if(g->n<2 || g->n>N || g->m<0 || g->m>LINES) return "Invalid network size";
    for(int i=0;i<g->n;i++){
        Bus b=g->bus[i];
        if((i==0 ? b.type!=SLACK : (b.type!=PQ && b.type!=PV)) ||
           !isfinite(b.p) || !isfinite(b.q) || !isfinite(b.v) || b.v<=0)
            return "Invalid bus data";
        s->V[i]=b.type==PQ ? 1 : b.v;
    }
    for(int k=0;k<g->m;k++){
        Branch e=g->line[k];
        int i=e.a,j=e.b;
        if(i<0 || j<0 || i>=g->n || j>=g->n || i==j ||
           !isfinite(e.r) || !isfinite(e.x) || e.r<0 || e.x<=0)
            return "Check line endpoints and R, X";
        Phasor y=1.0/(e.r+I*e.x);
        s->Y[i][i]+=y; s->Y[j][j]+=y;
        s->Y[i][j]-=y; s->Y[j][i]-=y;
    }
    bool seen[N]={true};
    for(int pass=1;pass<g->n;pass++)
        for(int i=0;i<g->n;i++) if(seen[i])
            for(int j=0;j<g->n;j++) if(s->Y[i][j]!=0) seen[j]=true;
    for(int i=1;i<g->n;i++) if(!seen[i]) return "Island detected - connect all buses";
    return NULL;
}

static Phasor injection(Result *s,int n,int i)
{
    Phasor current=0;
    for(int j=0;j<n;j++) current+=s->Y[i][j]*s->V[j];
    return s->V[i]*conj(current);
}

static void sweep(const Grid *g,Result *s)
{
    for(int i=1;i<g->n;i++){
        Bus b=g->bus[i];
        double q=b.type==PQ ? b.q/BASE : cimag(injection(s,g->n,i));
        Phasor rhs=conj((b.p/BASE+I*q)/s->V[i]);
        // In-place updates use this sweep's newest available voltages.
        for(int j=0;j<g->n;j++) if(i!=j) rhs-=s->Y[i][j]*s->V[j];
        Phasor v=rhs/s->Y[i][i];
        s->V[i]=b.type==PV ? b.v*v/cabs(v) : v;
    }
}

#define D (2*N)
// Gaussian elimination with partial pivoting on [J | mismatch].
static bool eliminate(int d,double a[D][D+1],double dx[D])
{
    for(int k=0;k<d;k++){
        int p=k;
        for(int i=k+1;i<d;i++) if(fabs(a[i][k])>fabs(a[p][k])) p=i;
        if(fabs(a[p][k])<1e-12) return false;
        for(int j=k;j<=d;j++){
            double t=a[p][j]; a[p][j]=a[k][j]; a[k][j]=t;
        }
        for(int i=k+1;i<d;i++){
            double f=a[i][k]/a[k][k];
            for(int j=k;j<=d;j++) a[i][j]-=f*a[k][j];
        }
    }
    for(int i=d-1;i>=0;i--){
        double t=a[i][d];
        for(int j=i+1;j<d;j++) t-=a[i][j]*dx[j];
        dx[i]=t/a[i][i];
    }
    return true;
}

// Polar Newton step. First angles for non-slack buses, then PQ magnitudes.
// Differentiate S_i = V_i * conj(sum_j Y_ij V_j) by the product rule.
static bool newton(const Grid *g,Result *s)
{
    double a[D][D+1]={0}, dx[D];
    int mag[N],d=g->n-1;
    for(int i=1;i<g->n;i++) mag[i]=g->bus[i].type==PQ ? d++ : -1;
    for(int i=1;i<g->n;i++){
        a[i-1][d]=g->bus[i].p/BASE-creal(s->S[i]);
        if(mag[i]>=0) a[mag[i]][d]=g->bus[i].q/BASE-cimag(s->S[i]);
        for(int j=1;j<g->n;j++){
            Phasor term=s->V[i]*conj(s->Y[i][j]*s->V[j]);
            Phasor diag=i==j ? s->S[i] : 0;
            Phasor angle=I*(diag-term);
            Phasor size=(diag+term)/cabs(s->V[j]);
            a[i-1][j-1]=creal(angle);
            if(mag[i]>=0) a[mag[i]][j-1]=cimag(angle);
            if(mag[j]>=0){
                a[i-1][mag[j]]=creal(size);
                if(mag[i]>=0) a[mag[i]][mag[j]]=cimag(size);
            }
        }
    }
    if(!eliminate(d,a,dx)) return false;
    for(int i=1;i<g->n;i++){
        double v=mag[i]>=0 ? cabs(s->V[i])+dx[mag[i]] : g->bus[i].v;
        if(v<=0) return false;
        s->V[i]=v*cexp(I*(carg(s->V[i])+dx[i-1]));
    }
    return true;
}

void solve(const Grid *g,int method,Result *s)
{
    *s=(Result){0};
    s->failure=assemble(g,s);
    if(s->failure) return;
    for(int k=0;;k++){
        double worst=0;
        for(int i=0;i<g->n;i++){
            Bus b=g->bus[i];
            Phasor z=s->S[i]=injection(s,g->n,i);
            if(!isfinite(creal(z)) || !isfinite(cimag(z)) || cabs(s->V[i])<1e-10){
                s->failure="Invalid voltage or power"; return;
            }
            if(i) worst=fmax(worst,fabs(b.p/BASE-creal(z)));
            if(b.type==PQ) worst=fmax(worst,fabs(b.q/BASE-cimag(z)));
        }
        s->steps=k; s->error[k]=worst;
        if(worst<=TOL) break;
        if(k==LIMIT){ s->failure="Iteration limit reached"; return; }
        if(method==SEIDEL) sweep(g,s);
        else if(!newton(g,s)){ s->failure="Newton step failed"; return; }
    }
    for(int k=0;k<g->m;k++){
        Branch e=g->line[k];
        Phasor current=(s->V[e.a]-s->V[e.b])/(e.r+I*e.x);
        s->from[k]=s->V[e.a]*conj(current);
        s->to[k]=-s->V[e.b]*conj(current);
        s->loss+=s->from[k]+s->to[k];
    }
}

