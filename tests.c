#include "grid.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>

static Result check(Grid g)
{
    Result a,b;
    solve(&g,NEWTON,&a); solve(&g,SEIDEL,&b);
    assert(!a.failure && !b.failure);
    Phasor sum=0,loss=0;
    for(int i=0;i<g.n;i++){
        assert(cabs(a.V[i]-b.V[i])<1e-7);
        sum+=a.S[i];
        Phasor row=0;
        for(int j=0;j<g.n;j++) row+=a.Y[i][j];
        assert(cabs(row)<1e-10);
        if(i) assert(fabs(creal(a.S[i])-g.bus[i].p/BASE)<=TOL);
        if(g.bus[i].type==PQ) assert(fabs(cimag(a.S[i])-g.bus[i].q/BASE)<=TOL);
        else assert(fabs(cabs(a.V[i])-g.bus[i].v)<1e-12);
    }
    for(int k=0;k<g.m;k++){
        Branch e=g.line[k];
        Phasor z=e.r+I*e.x;
        double current=cabs((a.V[e.a]-a.V[e.b])/z);
        loss+=z*current*current;
    }
    assert(cabs(loss-sum)<1e-10 && cabs(loss-a.loss)<1e-10);
    printf("%d buses  NR %d  GS %d  V2 %.9f  loss %.7f MW\n",g.n,a.steps,b.steps,cabs(a.V[1]),BASE*creal(loss));
    return a;
}
int main(void)
{
    Grid g=example(0);
    Result r=check(g);
    // Analytic high-voltage root for the original constant-power case.
    assert(cabs(r.V[1]-(0.5+sqrt(.222704)-.036*I))<1e-8);
    g.bus[1].p=g.bus[1].q=0;
    r=check(g); assert(r.steps==0 && r.loss==0);
    g=example(1); check(g);
    g.line[3]=g.line[0]; g.m++;
    r=check(g); assert(cabs(r.Y[0][1]+2.0/(.02+.08*I))<1e-12);
    check(example(2));
    g=example(1); g.m=1; solve(&g,NEWTON,&r); assert(r.failure);
    g=example(0); g.line[0].x=0; solve(&g,NEWTON,&r); assert(r.failure);
    g=example(0); g.bus[1].p=-1500; g.bus[1].q=-600;
    solve(&g,SEIDEL,&r); assert(r.failure);
    puts("All checks passed.");
}
