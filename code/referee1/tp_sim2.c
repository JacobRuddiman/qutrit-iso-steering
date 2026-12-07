// Referee simulator for Theorem TP (tilted pair-normal chain), instance kappa=3/4, a=3/8, c0=1/4, c2=0.
// Integrator: Strang splitting over pair normals; every sub-flow L_u is integrated EXACTLY in time
// (X_u follows the linear ODE exactly, the phase gets an exact Gaussian increment with variance
//  ln(X1/(X0 E)); from X_u = 0 the phase is uniform, which is the entrance law). No Euler step.
// Usage: tp_sim frame.txt N seed hmax mode out.txt
//  mode 0 = theorem; 1 = hard label rule (alpha=1); 2 = kick constant c0 -> 0.35 (births unchanged);
//  mode 3 = tilt a in the kick variance -> 0.30 (births unchanged)
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include <stdint.h>
#include <string.h>
typedef double complex cd;
#define MAXN 12
#define MAXP 70
#define NB 40
#define NPH 16
#define NRB 50
static uint64_t s[4];
static inline uint64_t rotl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static inline uint64_t nxt(void){uint64_t r=rotl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rotl(s[3],45);return r;}
static uint64_t sm(uint64_t *x){uint64_t z=(*x+=0x9e3779b97f4a7c15ULL);z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;return z^(z>>31);}
static inline double uni(void){return ((nxt()>>11)+0.5)*(1.0/9007199254740992.0);}
static int havg=0; static double gsp;
static inline double gauss(void){ if(havg){havg=0;return gsp;} double u=uni(),v=uni(); double r=sqrt(-2*log(u)); gsp=r*sin(2*M_PI*v); havg=1; return r*cos(2*M_PI*v);}
static inline cd cgauss(void){ double u=uni(),v=uni(); double r=sqrt(-log(u)); return r*cexp(I*2*M_PI*v);} // E|g|^2=1
static inline cd dot(const cd*a,const cd*b){return conj(a[0])*b[0]+conj(a[1])*b[1]+conj(a[2])*b[2];}
int n,m; double p[MAXN]; cd phi[MAXN][3];
int pj[MAXP],pk[MAXP]; double ppi[MAXP],pc[MAXP],cum[MAXP]; cd pu[MAXP][3], pe2[MAXP][3], pe2k[MAXP][3];
double KAP=0.75,A=0.375,C0=0.25, C0K=0.25, AK=0.375; int HARD=0; double EPS2=0;
static inline void kick(cd*z,int q,double E){
  cd w=dot(pu[q],z); double X0=creal(w)*creal(w)+cimag(w)*cimag(w);
  cd a1=dot(phi[pj[q]],z), a2=dot(phi[pk[q]],z);
  double v=C0K+AK*(creal(a1)*creal(a1)+cimag(a1)*cimag(a1)+creal(a2)*creal(a2)+cimag(a2)*cimag(a2));
  if(EPS2>0){ // smoothed chain: noise variance pi v X/(X+dl), dl = EPS2 v ; exact sub-flow by the implicit solution
    double dl=EPS2*v, Xs=v/KAP-dl; if(X0<=0) return; double ks=-log(E); // ks = kappa*pi*tau
    double c1=dl/Xs, c2=(Xs+dl)/Xs, X1;
    if(fabs(X0-Xs)<1e-13*Xs){ X1=X0; }
    else { // G(X)=c1 ln(X/X0) - c2 ln((Xs-X)/(Xs-X0)) - ks = 0, X between X0 and Xs (monotone in X)
      double lo=X0, hi=Xs; for(int it=0;it<60;it++){ double mid=(X0<Xs)?0.5*(lo+hi):0.5*(lo+hi); double G=c1*log(mid/X0)-c2*log((Xs-mid)/(Xs-X0))-ks; if(G>0) hi=mid; else lo=mid; if(fabs(hi-lo)<1e-14*fabs(hi)) break; }
      X1=0.5*(lo+hi); }
    double V=0; if(fabs(Xs-X0)>1e-13*Xs && fabs(Xs-X1)>0) V=(v/(KAP*Xs))*log(X1*fabs(Xs-X0)/(X0*fabs(Xs-X1))); else V=v/(X0+dl)*ks/KAP;
    if(V<0)V=0; cd w1=w*sqrt(X1/X0)*cexp(I*sqrt(V)*gauss()); cd d=w1-w; z[0]+=d*pu[q][0]; z[1]+=d*pu[q][1]; z[2]+=d*pu[q][2]; return; }
  double Xi=v/KAP; double X1=Xi+(X0-Xi)*E; cd w1;
  if(X1<0) X1=0;
  if(X0<1e-280){ w1=sqrt(X1)*cexp(I*2*M_PI*uni()); }
  else { double V=log(X1/(X0*E)); if(V<0)V=0; if(V>400){ w1=sqrt(X1)*cexp(I*2*M_PI*uni()); } else { w1=w*sqrt(X1/X0)*cexp(I*sqrt(V)*gauss()); } }
  cd d=w1-w; z[0]+=d*pu[q][0]; z[1]+=d*pu[q][1]; z[2]+=d*pu[q][2];
}
int main(int argc,char**argv){
  if(argc<7){fprintf(stderr,"usage\n");return 1;}
  FILE*f=fopen(argv[1],"r"); long N=atol(argv[2]); uint64_t seed=strtoull(argv[3],0,10); double hmax=atof(argv[4]); int mode=atoi(argv[5]);
  if(mode==1)HARD=1; if(mode==2)C0K=0.35; if(mode==3)AK=0.30; if(argc>7)EPS2=atof(argv[7]);
  if(fscanf(f,"%d",&n)!=1)return 2;
  for(int a=0;a<n;a++){ double re,im; if(fscanf(f,"%lf",&p[a])!=1)return 2; for(int i=0;i<3;i++){ if(fscanf(f,"%lf %lf",&re,&im)!=2)return 2; phi[a][i]=re+I*im; } }
  // probes
  int nprobe; cd probe[100][3]; if(fscanf(f,"%d",&nprobe)!=1)return 2;
  for(int a=0;a<nprobe;a++){ double re,im; for(int i=0;i<3;i++){ if(fscanf(f,"%lf %lf",&re,&im)!=2)return 2; probe[a][i]=re+I*im; } }
  int nk; cd kv[20][3]; if(fscanf(f,"%d",&nk)!=1)return 2;
  for(int a=0;a<nk;a++){ double re,im; for(int i=0;i<3;i++){ if(fscanf(f,"%lf %lf",&re,&im)!=2)return 2; kv[a][i]=re+I*im; } }
  fclose(f);
  uint64_t x=seed*0x9E3779B97F4A7C15ULL+12345; for(int i=0;i<4;i++)s[i]=sm(&x);
  m=0; double tot=0;
  for(int j=0;j<n;j++)for(int k=j+1;k<n;k++){ cd ip=dot(phi[j],phi[k]); double c=creal(ip)*creal(ip)+cimag(ip)*cimag(ip); if(1-c<1e-12)continue;
    pj[m]=j;pk[m]=k;pc[m]=c;ppi[m]=3*p[j]*p[k]*(1-c); tot+=ppi[m];
    cd cr[3]={phi[j][1]*phi[k][2]-phi[j][2]*phi[k][1],phi[j][2]*phi[k][0]-phi[j][0]*phi[k][2],phi[j][0]*phi[k][1]-phi[j][1]*phi[k][0]};
    double nr=sqrt(1-c); for(int i=0;i<3;i++){ pu[m][i]=conj(cr[i])/nr; pe2[m][i]=(phi[k][i]-ip*phi[j][i])/nr; pe2k[m][i]=(phi[j][i]-conj(ip)*phi[k][i])/nr; }
    m++; }
  if(fabs(tot-1)>1e-9){fprintf(stderr,"pair weights sum %.12f\n",tot);return 3;}
  double acc=0; for(int q=0;q<m;q++){acc+=ppi[q];cum[q]=acc;}
  // accumulators
  static double cnt[MAXN], S2re[MAXN][9],S2im[MAXN][9],Q2re[MAXN][9],Q2im[MAXN][9], own1[MAXN],own2[MAXN];
  static double pseudo_re[9],pseudo_im[9], m4re[81],m4im[81],m4sq[81];
  static double hX[100][NB], hPh[100][NPH], small3[100], small2[100], hR[NRB];
  static double cfc[20],cfc2[20],cfs[20],cfs2[20];
  static double bcnt[MAXN]; double sumT=0; double nsteps_tot=0;
  double alpha_; cd z[3];
  double Eh[MAXP];
  for(long it=0;it<N;it++){
    // birth
    double r=uni()*tot; int q=0; while(q<m-1 && cum[q]<r) q++;
    int j=pj[q],k=pk[q]; double c=pc[q];
    double r2=uni(); cd g1=cgauss(),g2=cgauss();
    if(r2<C0){ for(int i=0;i<3;i++) z[i]=g1*phi[j][i]+g2*pe2[q][i]; }
    else { // size-biased along phi_j or phi_k: |g1|^2 ~ Gamma(2)
      double R=-log(uni()*uni()); g1=sqrt(R)*cexp(I*2*M_PI*uni());
      if(r2<C0+A){ for(int i=0;i<3;i++) z[i]=g1*phi[j][i]+g2*pe2[q][i]; }
      else { for(int i=0;i<3;i++) z[i]=g1*phi[k][i]+g2*pe2k[q][i]; } }
    cd aj=dot(phi[j],z), ak=dot(phi[k],z); double Xj=creal(aj*conj(aj)), Xk=creal(ak*conj(ak));
    if(EPS2>0){ // interior birth: X_u from survival function dl e^{-X}/(X+dl), uniform phase
      double dl=EPS2*(C0+A*(Xj+Xk)), lu=log(uni()); double lo=0,hi=1; while(log(dl)-hi-log(hi+dl)>lu) hi*=2;
      for(int it=0;it<80;it++){ double mid=0.5*(lo+hi); if(log(dl)-mid-log(mid+dl)>lu) lo=mid; else hi=mid; }
      cd wb=sqrt(0.5*(lo+hi))*cexp(I*2*M_PI*uni()); for(int i=0;i<3;i++) z[i]+=wb*pu[q][i]; }
    alpha_=HARD?1.0:sqrt(1-c);
    int big=(Xj>Xk)?j:k, sml=(Xj>Xk)?k:j; int lab=(uni()<0.5*(1+alpha_))?big:sml;
    bcnt[lab]+=1;
    // evolution
    double T=-log(uni()); sumT+=T;
    int ns=(int)ceil(T/hmax); if(ns<1)ns=1; double h=T/ns;
    // graded first step: h/16,h/16,h/8,h/4,h/2 then ns-1 steps of h
    double sub[5]={h/16,h/16,h/8,h/4,h/2};
    for(int st=0; st<ns+4; st++){
      double hh=(st<5)?sub[st]:h;
      if(st<5 || st==5){ for(int qq=0;qq<m;qq++) Eh[qq]=exp(-KAP*ppi[qq]*hh*0.5); }
      for(int qq=0;qq<m;qq++) kick(z,qq,Eh[qq]);
      for(int qq=m-1;qq>=0;qq--) kick(z,qq,Eh[qq]);
      nsteps_tot+=1;
    }
    // statistics
    cnt[lab]+=1;
    for(int a=0;a<3;a++)for(int b=0;b<3;b++){ cd e=z[a]*conj(z[b]); S2re[lab][3*a+b]+=creal(e); S2im[lab][3*a+b]+=cimag(e); Q2re[lab][3*a+b]+=creal(e)*creal(e); Q2im[lab][3*a+b]+=cimag(e)*cimag(e);
      cd pe=z[a]*z[b]; pseudo_re[3*a+b]+=creal(pe); pseudo_im[3*a+b]+=cimag(pe); }
    cd al=dot(phi[lab],z); double Xl=creal(al*conj(al)); own1[lab]+=Xl; own2[lab]+=Xl*Xl;
    for(int a=0;a<3;a++)for(int b=0;b<3;b++)for(int cc=0;cc<3;cc++)for(int d=0;d<3;d++){ cd e=z[a]*conj(z[b])*z[cc]*conj(z[d]); int ix=((a*3+b)*3+cc)*3+d; m4re[ix]+=creal(e); m4im[ix]+=cimag(e); m4sq[ix]+=creal(e)*creal(e); }
    double rr=creal(dot(z,z)); double ur=1-exp(-rr)*(1+rr+0.5*rr*rr); int ib=(int)(ur*NRB); if(ib>=NRB)ib=NRB-1; hR[ib]+=1;
    for(int a=0;a<nprobe;a++){ cd wv=dot(probe[a],z); double X=creal(wv*conj(wv)); double uu=1-exp(-X); int b=(int)(uu*NB); if(b>=NB)b=NB-1; hX[a][b]+=1; if(X<1e-3)small3[a]+=1; if(X<1e-2)small2[a]+=1;
      double ph=(carg(wv)+M_PI)/(2*M_PI); int bp=(int)(ph*NPH); if(bp>=NPH)bp=NPH-1; if(bp<0)bp=0; hPh[a][bp]+=1; }
    for(int a=0;a<nk;a++){ double t=creal(dot(kv[a],z)); double cs=cos(t),sn=sin(t); cfc[a]+=cs;cfc2[a]+=cs*cs;cfs[a]+=sn;cfs2[a]+=sn*sn; }
  }
  char tmp[600]; snprintf(tmp,600,"%s.tmp",argv[6]); FILE*o=fopen(tmp,"w");
  fprintf(o,"N %ld n %d m %d nprobe %d nk %d mode %d hmax %g seed %llu sumT %.10g nsteps %.10g\n",N,n,m,nprobe,nk,mode,hmax,(unsigned long long)seed,sumT,nsteps_tot);
  fprintf(o,"cnt"); for(int a=0;a<n;a++)fprintf(o," %.17g",cnt[a]); fprintf(o,"\n");
  for(int a=0;a<n;a++){ fprintf(o,"S2 %d",a); for(int i=0;i<9;i++)fprintf(o," %.17g %.17g %.17g %.17g",S2re[a][i],S2im[a][i],Q2re[a][i],Q2im[a][i]); fprintf(o,"\n"); }
  fprintf(o,"own"); for(int a=0;a<n;a++)fprintf(o," %.17g %.17g",own1[a],own2[a]); fprintf(o,"\n");
  fprintf(o,"pseudo"); for(int i=0;i<9;i++)fprintf(o," %.17g %.17g",pseudo_re[i],pseudo_im[i]); fprintf(o,"\n");
  fprintf(o,"m4"); for(int i=0;i<81;i++)fprintf(o," %.17g %.17g %.17g",m4re[i],m4im[i],m4sq[i]); fprintf(o,"\n");
  fprintf(o,"hR"); for(int i=0;i<NRB;i++)fprintf(o," %.17g",hR[i]); fprintf(o,"\n");
  for(int a=0;a<nprobe;a++){ fprintf(o,"probe %d %.17g %.17g",a,small3[a],small2[a]); for(int i=0;i<NB;i++)fprintf(o," %.17g",hX[a][i]); for(int i=0;i<NPH;i++)fprintf(o," %.17g",hPh[a][i]); fprintf(o,"\n"); }
  fprintf(o,"cf"); for(int a=0;a<nk;a++)fprintf(o," %.17g %.17g %.17g %.17g",cfc[a],cfc2[a],cfs[a],cfs2[a]); fprintf(o,"\n");
  fclose(o); rename(tmp,argv[6]); return 0;
}
