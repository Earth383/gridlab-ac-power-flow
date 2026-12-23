#include "raylib.h"
#include "raymath.h"
#include "grid.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define W 1160
#define H 800
#define RGBX(x) GetColor(0x##x##ff)
#define ink RGBX(162f42)
#define soft RGBX(506a7a)
#define sea RGBX(007b71)
#define blue RGBX(2866bd)
#define rust RGBX(b44726)
#define pale RGBX(e7eff3)
#define mint RGBX(d6f4eb)
#define gold RGBX(ffc869)
#define BOX(x,y,w,h) (Rectangle){x,y,w,h}

static Grid g;
static Result result[2];
static int method, bus=1, edge=-1, mode, start=-1, drag=-1;
static Font normal,bold;
static Vector2 mouse;
static bool click;
static const char *types[]={"Slack","PQ","PV"};
static const char *message;
static double until;
static void note(const char *msg){message=msg;until=GetTime()+3;}
static void refresh(void){
    solve(&g,NEWTON,&result[0]);
    solve(&g,SEIDEL,&result[1]);
}
static void resetSelection(void){bus=1; edge=drag=start=-1; mode=0; refresh();}
static void pick(int id){g=example(id);resetSelection();}

static bool saveCase(void){
    FILE *f=fopen("network.txt","w");
    if(!f) return false;
    fprintf(f,"%d %d\n",g.n,g.m);
    for(int i=0;i<g.n;i++){
        Bus b=g.bus[i];
        fprintf(f,"%d %.17g %.17g %.17g %.9g %.9g\n",b.type,b.p,b.q,b.v,b.x,b.y);
    }
    for(int k=0;k<g.m;k++){
        Branch e=g.line[k]; fprintf(f,"%d %d %.17g %.17g\n",e.a+1,e.b+1,e.r,e.x);
    }
    bool ok=!ferror(f); return fclose(f)==0 && ok;
}
static bool loadCase(void){
    FILE *f=fopen("network.txt","r"); if(!f)return false;
    Grid t={0};
    if(fscanf(f,"%d%d",&t.n,&t.m)!=2 || t.n<2 || t.n>N || t.m<0 || t.m>LINES) goto bad;
    for(int i=0;i<t.n;i++){
        Bus *b=&t.bus[i];
        if(fscanf(f,"%d%lf%lf%lf%f%f",&b->type,&b->p,&b->q,&b->v,&b->x,&b->y)!=6 ||
           (i==0?b->type!=SLACK:(b->type!=PQ && b->type!=PV)) ||
           !(fabs(b->p)<=9999 && fabs(b->q)<=9999 && b->v>=.5 && b->v<=1.5 &&
             b->x>=65 && b->x<=675 && b->y>=40 && b->y<=355)) goto bad;
    }
    for(int k=0;k<t.m;k++){
        Branch *e=&t.line[k];
        if(fscanf(f,"%d%d%lf%lf",&e->a,&e->b,&e->r,&e->x)!=4 ||
           e->a<1 || e->a>t.n || e->b<1 || e->b>t.n || e->a==e->b ||
           !(e->r>=0 && e->r<=10 && e->x>=.001 && e->x<=10)) goto bad;
        e->a--; e->b--;
    }
    fclose(f);g=t;resetSelection();return true;
bad:
    fclose(f);return false;
}
static bool exportCase(void){
    Result *s=&result[method]; if(s->failure)return false;
    FILE *f=fopen("results.csv","w"); if(!f)return false;
    fprintf(f,"Solver,Iterations,Max_mismatch_pu,Base_MVA\n%s,%d,%.10g,%.0f\n",
        method?"GS":"NR",s->steps,s->error[s->steps],BASE);
    fprintf(f,"Bus,Type,V_pu,Angle_deg,P_MW,Q_MVAr\n");
    for(int i=0;i<g.n;i++)
        fprintf(f,"%d,%s,%.10g,%.10g,%.10g,%.10g\n",i+1,types[g.bus[i].type],
            cabs(s->V[i]),DEG*carg(s->V[i]),BASE*creal(s->S[i]),BASE*cimag(s->S[i]));
    fprintf(f,"From,To,P_from_MW,Q_from_MVAr,P_to_MW,Q_to_MVAr,Loss_MW,Absorbed_MVAr\n");
    for(int k=0;k<g.m;k++){
        Phasor a=BASE*s->from[k],b=BASE*s->to[k];
        fprintf(f,"%d,%d,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g\n",g.line[k].a+1,
                g.line[k].b+1,creal(a),cimag(a),creal(b),cimag(b),creal(a+b),cimag(a+b));
    }
    bool ok=!ferror(f);return fclose(f)==0 && ok;
}

static void box(Rectangle r,Color c){DrawRectangleRounded(r,.18f,8,c);}
static void txt(int x,int y,int size,const char *str,Color c,bool heavy){
    DrawTextEx(heavy?bold:normal,str,(Vector2){x,y},size,0,c);
}
static void center(int x,int y,int size,const char *str,Color c){
    txt(x-(int)MeasureTextEx(bold,str,size,0).x/2,y,size,str,c,true);
}
static bool over(Rectangle r){return CheckCollisionPointRec(mouse,r);}
static bool button(int x,int y,int w,const char *str,bool on){
    Rectangle r=BOX(x,y,w,32);
    bool hover=over(r);
    box(r,on?sea:hover?RGBX(c9e6e4):pale);
    center(x+w/2,y+6,17,str,on?WHITE:ink);
    return hover && click;
}
static void row(int y,const char *label,const char *val){
    txt(826,y,17,label,soft,false);
    txt(985,y,17,val,ink,true);
}
static void adjust(int y,const char *label,double *v,double step,double low,double high){
    txt(826,y+6,17,label,soft,true);
    int change=0;
    if(button(962,y,32,"-",false)) change=-1;
    if(button(1088,y,32,"+",false)) change=1;
    if(change){
        *v=fmax(low,fmin(high,*v+change*step));
        if(fabs(*v)<1e-10) *v=0;
        refresh();
    }
    center(1041,y+5,18,TextFormat("%.3f",*v),ink);
}
static Vector2 pos(int i){ return (Vector2){40+g.bus[i].x,145+g.bus[i].y}; }
static void editNetwork(void){
    if(IsKeyPressed(KEY_ESCAPE)){mode=0;start=-1;}
    if(!IsMouseButtonDown(0)) drag=-1;
    if(drag>=0){
        g.bus[drag].x=Clamp(mouse.x-40,65,675);
        g.bus[drag].y=Clamp(mouse.y-145,40,355);
    }
    if(!click || !over(BOX(40,145,740,410)))return;
    for(int i=g.n-1;i>=0;i--){
        if(Vector2Distance(mouse,pos(i))>27) continue;
        if(mode==2){
            if(start<0){start=i;return;}
            if(start==i){start=-1;return;}
            if(g.m>=LINES){note("Line limit reached");return;}
            edge=g.m++;bus=-1;
            g.line[edge]=(Branch){start,i,.02,.08};
            mode=0;start=-1;refresh();
        }else{bus=drag=i;edge=-1;mode=0;}
        return;
    }
    if(mode==1){
        if(g.n==N){note("Bus limit reached");return;}
        bus=g.n++;edge=-1;
        g.bus[bus]=(Bus){PQ,-20,-5,1,Clamp(mouse.x-40,65,675),Clamp(mouse.y-145,40,355)};
        mode=2;start=bus;refresh();return;
    }
    if(mode==0){
        for(int k=0;k<g.m;k++){
            Branch e=g.line[k];
            Vector2 p=pos(e.a),q=pos(e.b);
            if(CheckCollisionPointLine(mouse,p,q,12) ||
               Vector2Distance(mouse,Vector2Lerp(p,q,.5f))<28){
                bus=-1;edge=k;return;
            }
        }
    }
}

static void network(void){
    Result *s=&result[method];
    box(BOX(26,84,768,486),WHITE);
    txt(48,99,23,"Single-line diagram",ink,true);
    const char *tools[]={"Select","+ Bus","+ Line"};
    for(int j=0;j<3;j++) if(button(496+j*94,98,87,tools[j],mode==j)){mode=j;start=-1;}
    DrawRectangleRec(BOX(40,145,740,410),RGBX(f4f8fa));
    for(int x=52;x<780;x+=22) for(int y=157;y<555;y+=22) DrawCircle(x,y,1,RGBX(d4e1e8));
    editNetwork();
    if(start>=0) DrawLineEx(pos(start),mouse,2,sea);
    for(int k=0;k<g.m;k++){
        Branch e=g.line[k];Vector2 a=pos(e.a),b=pos(e.b);
        Color c=edge==k?blue:s->failure?soft:sea;
        DrawLineEx(a,b,edge==k?5:3,c);
        Vector2 mid=Vector2Lerp(a,b,.5f);
        const char *tag=TextFormat("L%d",k+1);
        if(!s->failure){
            double p=BASE*creal(s->from[k]);
            tag=TextFormat("%.2f MW",fabs(p));
            Vector2 u=Vector2Normalize(Vector2Subtract(b,a));
            if(fabs(p)>.0001){
                if(p<0)u=Vector2Negate(u);
                Vector2 tip=Vector2Add(mid,Vector2Scale(u,11));
                Vector2 tail=Vector2Subtract(mid,Vector2Scale(u,6));
                Vector2 v={-u.y*7,u.x*7};
                DrawLineEx(tip,Vector2Add(tail,v),4,c);
                DrawLineEx(tip,Vector2Subtract(tail,v),4,c);
            }
        }
        box(BOX(mid.x-48,mid.y-36,96,24),WHITE);
        center(mid.x,mid.y-34,16,tag,c);
    }
    for(int i=0;i<g.n;i++){
        Vector2 p=pos(i); int t=g.bus[i].type;
        if(bus==i || start==i)DrawCircleV(p,29,RGBX(93dcd1));
        DrawCircleV(p,23,t==SLACK?ink:t==PQ?sea:blue);
        center(p.x,p.y-13,21,TextFormat("%02d",i+1),WHITE);
        center(p.x,p.y-48,16,types[t],ink);
        if(!s->failure){
            double v=cabs(s->V[i]);
            box(BOX(p.x-66,p.y+28,132,25),WHITE);
            center(p.x,p.y+30,16,TextFormat("%.3f / %.2f deg",v,DEG*carg(s->V[i])),v<.95||v>1.05?rust:ink);
        }
    }
}

static void inspector(void){
    Result *s=&result[method];
    box(BOX(808,84,326,486),WHITE);
    txt(826,100,22,bus>=0?TextFormat("Bus %02d   /   %s",bus+1,types[g.bus[bus].type]):
        TextFormat("Line %02d   /   %d to %d",edge+1,g.line[edge].a+1,g.line[edge].b+1),ink,true);
    if(button(1050,98,32,"<",false)){
        if(bus>=0)bus=(bus+g.n-1)%g.n;else edge=(edge+g.m-1)%g.m;
    }
    if(button(1088,98,32,">",false)){
        if(bus>=0)bus=(bus+1)%g.n;else edge=(edge+1)%g.m;
    }
    DrawLine(826,144,1118,144,pale);
    if(bus>=0){
        Bus *b=&g.bus[bus];
        if(bus){
            if(button(826,161,140,"PQ bus",b->type==PQ)){b->type=PQ;refresh();}
            if(button(974,161,146,"PV bus",b->type==PV)){b->type=PV;refresh();}
            adjust(209,"P net (MW)",&b->p,5,-9999,9999);
        } else txt(826,171,17,"Reference angle fixed at 0 deg",soft,false);
        if(b->type==PQ)adjust(251,"Q net (MVAr)",&b->q,5,-9999,9999);
        else adjust(251,"Voltage (pu)",&b->v,.01,.5,1.5);
        txt(826,296,16,bus?"Negative injection means demand.":"P and Q balance the network.",soft,false);
        if(!s->failure){
            row(350,"Voltage (pu)",TextFormat("%.6f",cabs(s->V[bus])));
            row(384,"Angle (deg)",TextFormat("%.4f",DEG*carg(s->V[bus])));
            row(418,"P net (MW)",TextFormat("%.4f",BASE*creal(s->S[bus])));
            row(452,"Q net (MVAr)",TextFormat("%.4f",BASE*cimag(s->S[bus])));
        }
        if(bus && g.n>2 && button(826,516,292,"Remove bus and attached lines",false)){
            int m=0;
            for(int k=0;k<g.m;k++){
                Branch e=g.line[k];if(e.a==bus||e.b==bus)continue;
                if(e.a>bus)e.a--;
                if(e.b>bus)e.b--;
                g.line[m++]=e;
            }
            for(int i=bus;i<g.n-1;i++)g.bus[i]=g.bus[i+1];
            g.n--;g.m=m;resetSelection();
        }
    }else{
        Branch *e=&g.line[edge];
        adjust(164,"R (pu)",&e->r,.005,0,10);
        adjust(208,"X (pu)",&e->x,.005,.001,10);
        txt(826,264,16,"Positive power enters the line.",soft,false);
        if(!s->failure){
            Phasor a=BASE*s->from[edge],b=BASE*s->to[edge];
            row(300,"From P (MW)",TextFormat("%.4f",creal(a)));
            row(332,"From Q (MVAr)",TextFormat("%.4f",cimag(a)));
            row(364,"To P (MW)",TextFormat("%.4f",creal(b)));
            row(396,"To Q (MVAr)",TextFormat("%.4f",cimag(b)));
            row(428,"Loss (MW)",TextFormat("%.4f",creal(a+b)));
            row(460,"Absorbed (MVAr)",TextFormat("%.4f",cimag(a+b)));
        }
        if(button(826,516,292,"Remove line",false)){
            for(int i=edge;i<g.m-1;i++)g.line[i]=g.line[i+1];
            g.m--;resetSelection();
        }
    }
}

static void summary(void){
    Result *s=&result[method];
    box(BOX(26,584,472,170),ink);
    txt(48,599,17,s->failure?"SOLVE FAILED":"CONVERGED",s->failure?gold:RGBX(8fe5d3),true);
    if(s->failure)txt(48,644,21,s->failure,gold,true);
    else{
        txt(48,632,17,"Slack supply",WHITE,false);
        txt(272,632,17,"Active loss",WHITE,false);
        txt(48,654,28,TextFormat("%.3f MW",BASE*creal(s->S[0])),WHITE,true);
        txt(272,654,28,TextFormat("%.3f MW",BASE*creal(s->loss)),gold,true);
        txt(48,708,17,TextFormat("%d iterations    /    Max mismatch %.2e pu",s->steps,s->error[s->steps]),WHITE,false);
    }
    box(BOX(512,584,622,170),WHITE);
    txt(532,597,18,"Max mismatch (pu)",ink,true);
    int last=1;
    for(int j=0;j<2;j++) if(!result[j].failure && result[j].steps>last)last=result[j].steps;
    for(int j=0;j<3;j++){
        int y=635+40*j;
        txt(533,y-9,15,TextFormat("1e%d",-4*j),soft,false);
        DrawLine(580,y,1106,y,pale);
    }
    for(int j=1;j>=0;j--){
        Result *r=&result[j];Color c=j?blue:sea;
        int x=810+j*152;
        DrawCircle(x,608,5,c);
        txt(x+12,597,17,TextFormat("%s   %s",j?"GS":"NR",r->failure?"failed":TextFormat("%d steps",r->steps)),c,true);
        if(r->failure)continue;
        Vector2 prev={0};
        for(int k=0;k<=r->steps;k++){
            Vector2 pt={580+526.0f*k/last,635-10*Clamp(log10(fmax(r->error[k],1e-9)),-9,1)};
            if(k)DrawLineEx(prev,pt,2.5f,c);
            if(k==r->steps)DrawCircleV(pt,4,c);
            prev=pt;
        }
    }
    txt(578,728,15,"0",soft,false);
    center(843,728,15,"Iteration",soft);
    txt(1090,728,15,TextFormat("%d",last),soft,false);
}

static void frame(void){
    ClearBackground(RGBX(e5edf1));
    DrawRectangle(0,0,W,70,ink);
    DrawCircle(35,35,10,RGBX(80e8cf));
    DrawLineEx((Vector2){35,35},(Vector2){55,22},3,WHITE);
    DrawLineEx((Vector2){35,35},(Vector2){55,48},3,WHITE);
    DrawCircle(55,22,5,gold);DrawCircle(55,48,5,gold);
    txt(72,15,31,"GridLab",WHITE,true);
    txt(197,24,17,"100 MVA",RGBX(bed2df),false);
    if(button(290,19,75,"2 bus",false))pick(0);
    if(button(371,19,75,"3 bus",false))pick(1);
    if(button(452,19,82,"PV case",false))pick(2);
    if(button(559,19,152,"Newton-Raphson",!method))method=0;
    if(button(717,19,135,"Gauss-Seidel",method))method=1;
    if(button(875,19,70,"Save",false))note(saveCase()?"Saved network.txt":"Save failed");
    if(button(951,19,70,"Load",false))note(loadCase()?"Loaded network.txt":"Check network.txt");
    if(button(1027,19,107,"Export CSV",false))note(exportCase()?"Saved results.csv":"Export needs a solution and a writable folder");
    inspector();network();summary();
    const char *hint=mode==1?"Click empty space to place a PQ bus.":mode==2?
        (start<0?"Choose the first bus. Esc cancels.":"Click another bus to connect. Esc cancels."):
        "Drag a bus to move it. Select a line for terminal flows. Orange voltage lies outside 0.95 - 1.05 pu.";
    txt(30,765,17,GetTime()<until?message:hint,soft,false);
    txt(955,765,17,TextFormat("%d buses   /   %d lines",g.n,g.m),ink,true);
}

int main(int argc,char **argv){
    bool demo=argc>1 && !strcmp(argv[1],"--preview");
    SetConfigFlags(FLAG_WINDOW_RESIZABLE|FLAG_MSAA_4X_HINT|(demo?FLAG_WINDOW_HIDDEN:0));
    InitWindow(W,H,"GridLab | AC power flow");
    if(!IsWindowReady())return 1;
    if(!demo){
        int mon=GetCurrentMonitor();
        float fit=fminf(1,fminf((GetMonitorWidth(mon)-40.0f)/W,(GetMonitorHeight(mon)-105.0f)/H));
        SetWindowSize(W*fit,H*fit);SetWindowPosition(20,32);
    }
    normal=LoadFontEx("C:/Windows/Fonts/segoeui.ttf",36,NULL,0);
    bold=LoadFontEx("C:/Windows/Fonts/segoeuib.ttf",36,NULL,0);
    SetTextureFilter(normal.texture,TEXTURE_FILTER_BILINEAR);
    SetTextureFilter(bold.texture,TEXTURE_FILTER_BILINEAR);
    SetExitKey(KEY_NULL);SetTargetFPS(60);
    pick(1);
    if(demo){
        RenderTexture2D page=LoadRenderTexture(W,H);
        BeginTextureMode(page);frame();EndTextureMode();
        Image shot=LoadImageFromTexture(page.texture);
        ImageFlipVertical(&shot);
        ExportImage(shot,"preview.png");
        UnloadImage(shot);UnloadRenderTexture(page);
    }
    while(!demo && !WindowShouldClose()){
        float scale=fminf(GetScreenWidth()/(float)W,GetScreenHeight()/(float)H);
        if(scale<=0){WaitTime(.05);PollInputEvents();continue;}
        Camera2D cam={.offset={(GetScreenWidth()-W*scale)/2,(GetScreenHeight()-H*scale)/2},.zoom=scale};
        mouse=GetScreenToWorld2D(GetMousePosition(),cam);
        click=IsMouseButtonPressed(0);
        BeginDrawing(); BeginMode2D(cam);frame();EndMode2D();EndDrawing();
    }
    UnloadFont(normal);UnloadFont(bold);CloseWindow();
    return 0;
}
