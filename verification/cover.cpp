#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <cassert>
using namespace std;
struct I {
 double x,r;
 I(double a=0, double b=0):x(a),r(b){}
 bool nz()const{return abs(x)>r;}
 double lo()const{return x-r;}
 double hi()const{return x+r;}
};
static inline I operator+(I a,I b){double x=a.x+b.x;return I(x, (a.r+b.r+abs(x)*3.e-16+1.e-100)*(1+4.e-15));}
static inline I operator-(I a){return I(-a.x,a.r);}
static inline I operator-(I a,I b){return a+-b;}
static inline I operator*(I a,I b){double x=a.x*b.x;return I(x, (abs(a.x)*b.r+(abs(b.x)+b.r)*a.r+abs(x)*3.e-16+1.e-100)*(1+4.e-15));}
static inline I sq(I x){return x*x;}
using R=I;
struct C {
 R x,y;
 C(R a=0,R b=0):x(a),y(b){}
};
inline C operator+(C a,C b){return C(a.x+b.x,a.y+b.y);}
inline C operator-(C a){return C(-a.x,-a.y);}
inline C operator-(C a,C b){return a+(-b);}
inline C operator*(C a,C b){return C(a.x*b.x-a.y*b.y,a.x*b.y+a.y*b.x);}
inline C bar(C a){return C(a.x,-a.y);}
inline R norm(C a){return sq(a.x)+sq(a.y);}
inline R D3(R *a,R *b,R *c,int i,int j,int k){
 return a[i]*(b[j]*c[k]-b[k]*c[j])+a[j]*(b[k]*c[i]-b[i]*c[k])+a[k]*(b[i]*c[j]-b[j]*c[i]);
}
static const double low=.48, high=.50;
long long visits=0, counts[5]={}; int maxdep=0; double minrad=1;
int region,flip,chart;
int test(I S,I U,I V){
 I pt[3];pt[chart]=1;pt[(chart+1)%3]=U;pt[(chart+2)%3]=V;
 R u=pt[0],v=pt[1],r=pt[2];C z(u,v);
 C a=C(3441,5994)+C(S)*C(686,-578),b=C(5285,-4722)+C(S)*C(-201,263),c=C(-720,1215)+C(S)*C(-1842,-2376);
 if(flip){a=-a;c=-bar(c);}
 a=a*C(1./8192);b=b*C(1./8192);c=c*C(1./8192);
 R L=norm(a)+norm(b)+norm(c);
 C Y[4]={a*C(r)+b*z,-a*bar(z)+bar(c)*z,-b*bar(z)-bar(c)*C(r),-c*bar(z)+bar(b)*C(r)-bar(a)*z};
 R mass=(flip?norm(z):sq(r))*L+norm(Y[1+flip]), den=(R(2)*norm(z)+sq(r))*L;
 if((region!=0 && (mass-R(low)*den).hi()<0)||(region!=2 && (mass-R(high)*den).lo()>0))return 0;
 R row[4][5]={{u,v,r,0,u},{Y[0].x,Y[0].y,Y[1].x+Y[3].x,Y[1].y-Y[3].y,Y[2].x},{-v,u,0,r,v},{-Y[0].y,Y[0].x,-Y[1].y-Y[3].y,Y[1].x-Y[3].x,-Y[2].y}};
 R w[5];
 for(int i=0;i<5;i++){
  int j=(i+1)%5,k=(i+2)%5,l=(i+3)%5,m=(i+4)%5;
  w[i]=row[0][j]*D3(row[1],row[2],row[3],k,l,m)-row[0][k]*D3(row[1],row[2],row[3],j,l,m)+row[0][l]*D3(row[1],row[2],row[3],j,k,m)-row[0][m]*D3(row[1],row[2],row[3],j,k,l);
 }
 C p(w[0],w[1]),q(w[2],w[3]);R t=w[4];
 C D=p*p+C(2)*bar(p)*C(t)+bar(q)*bar(q);R E=R(4)*(p*q).x;
 if((w[2]*D.y-w[3]*D.x).nz()||(t*D.y-E*w[3]).nz()||(t*D.x-E*w[2]).nz())return 1;
 bool reg=false;for(R d:w)reg|=d.nz();
 if(reg){
  C wt[6]={{1,0},{.5,I(.8660254037844386,2e-16)},{-.5,I(.8660254037844386,2e-16)},{-1,0},{-.5,I(-.8660254037844386,2e-16)},{.5,I(-.8660254037844386,2e-16)}};
  R n[5],s[5],m[5];
  for(int j=0;j<5;j++){
   n[j]=R(2)*(z*wt[(2*j)%6]).x+R(j%2?-1:1)*r;
   C y=(Y[0]*wt[2*j%6]+Y[2]*wt[4*j%6])+(Y[1]*wt[3*j%6]+Y[3]*wt[5*j%6]);
   s[j]=y.x;m[j]=y.y;
  }
  R det;
  for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){
   int k[3],l=0;
   for(int a=0;a<5;a++)if(a!=i&&a!=j)k[l++]=a;
   det=det+n[i]*n[j]*sq(D3(n,s,m,k[0],k[1],k[2]));
  }
  if(det.hi()<0)return 2;
 }
 double box[3][2]={{-.41069046,.15264506},{.34643039,-.23536131},{-.80917906,-.26110020}};
 int h=region==0&&flip&&chart==2?0:region==2&&!flip&&chart==2?1:region==2&&flip&&chart==0?2:-1;
 if(h>=0 && abs(U.x-box[h][0])+U.r<.0000099 && abs(V.x-box[h][1])+V.r<.0000099)return 3;
 return -1;
}
bool visit(I S,I U,I V,int dep){
 int k=test(S,U,V);
 visits++; maxdep=max(maxdep,dep);
 if(k>=0){counts[k]++;return true;}
 if(dep>87||visits>200000000){
  printf("Unresolved region %d flip %d chart %d  s,u,v %.12g %.12g %.12g  width %.3g %.3g %.3g\n",region,flip,chart,S.x,U.x,V.x,S.r,U.r,V.r);return false;
 }
 I *p=&U;
 if(V.r>U.r)p=&V;
 if(S.r*.22>p->r)p=&S;
 double x=p->x,h=p->r/2; assert((x+h)-x==h && (x-h)-x==-h); minrad=min(minrad,h);
 *p=I(x-h,h);
 if(!visit(S,U,V,dep+1))return false;
 *p=I(x+h,h);
 return visit(S,U,V,dep+1);
}
int main(int argc,char**argv){
 for(int ind=0;ind<18;ind++){
  if(argc>1&&ind!=atoi(argv[1]))continue;
  region=ind/6;flip=ind/3%2;chart=ind%3;visits=0;maxdep=0;minrad=1;fill(counts,counts+5,0);
  I S=region==0?I(.14,1e-16):region==1?I(.5625,.4375):I(1);
  bool ok=visit(S,I(0,1),I(0,1),0);
  printf("%d %s %lld %lld %lld %lld %lld\n",ind,ok?"pass":"fail",visits,counts[0],counts[1],counts[2],counts[3]);printf("audit %d maxdep %d minrad %.16g\n",ind,maxdep,minrad);fflush(stdout);
 }
}

