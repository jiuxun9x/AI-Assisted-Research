#include <array>
#include <vector>
#include <iostream>
#include <fstream>
#include <cmath>
#include <cstdint>
#include <cstdlib>
using namespace std;
constexpr int NN=72;
using V=array<double,NN>;
struct Tab{array<V,16>x,y;};
struct Vec{V x,y; double b[4],pen;};
struct Four { double a,b,c,d; };
void rd(istream&f,double*p,int n){f.read(reinterpret_cast<char*>(p),8*n);}
double node(int a,int b,int n,const Tab&R,const Tab&F,double y,double z,const vector<int>&Y,const vector<Vec>&vs,const vector<Four>&q,const V&w,double c2,double s2){
 Tab Q{}, H{};
 for(int l=0;l<16;l++){
   for(int j=1;j<n;j++){
     int k=Y[j];double u=k<0?0:H.x[l][k],v=k<0?0:H.y[l][k];
     double g=F.x[l][j]+y*u-z*v,h=F.y[l][j]+z*u+y*v;
     H.x[l][j]=g;H.y[l][j]=h;
     Q.x[l][j]=2*g-R.x[l][j];Q.y[l][j]=2*h-R.y[l][j];
   }
 }
 double top=0;
 for(auto p:q){
    array<V,4>ar,ai;
    for(int j0=0;j0<4;j0++){
     #pragma omp simd
     for(int j=3;j<n;j++){
       ar[j0][j]=.1*(Q.x[j0][j]+p.a*Q.x[4+j0][j]+p.b*Q.x[8+j0][j]+p.c*Q.x[12+j0][j]);
       ai[j0][j]=.1*(Q.y[j0][j]+p.a*Q.y[4+j0][j]+p.b*Q.y[8+j0][j]+p.c*Q.y[12+j0][j]);
     }
    }
    for(auto &v:vs){
      double s=0,x0=v.b[0],y0=v.b[1],z0=v.b[2];
      #pragma omp simd reduction(+:s)
      for(int j=3;j<n;j++){
       double x=v.x[j]+ar[0][j]+x0*ar[1][j]+y0*ar[2][j]+z0*ar[3][j];
       double y1=v.y[j]+ai[0][j]+x0*ai[1][j]+y0*ai[2][j]+z0*ai[3][j];
       s+=w[j]*(std::sqrt(x*x+y1*y1)+1.e-8);
      }
      s+=.6056506-v.pen-.0285*(1+p.a*x0+p.b*v.b[3]+p.c*(c2*v.b[2]-s2*v.b[1]));
      if(s>top)top=s;
    }
 }
 return top;
}
int main(int argc,char **argv){
 ifstream f(argv[1],ios::binary);double cfg[6];rd(f,cfg,6);
 int n=cfg[0],p=cfg[1],nv=cfg[2],nq=cfg[3];double c2=cfg[4],s2=cfg[5];
 if(n>NN||p<1||p>256||nv>1000||nq>500)return 2;
 vector<int>X(n),Y(n);V w;rd(f,w.data(),n);
 for(auto *a:{&X,&Y})for(int&i:*a){double x;rd(f,&x,1);i=x;}
 Tab R;for(auto *d:{&R.x,&R.y})for(auto &a:*d)rd(f,a.data(),n);
 vector<double>x(p),y(p);rd(f,x.data(),p);rd(f,y.data(),p);
 vector<Four>q(nq);for(auto &v:q){double a[3];rd(f,a,3);v={a[0],a[1],a[2],-s2};}
 vector<Vec>vs(nv);
 for(auto&v:vs){rd(f,v.b,3);rd(f,&v.pen,1);rd(f,v.x.data(),n);rd(f,v.y.data(),n);v.b[3]=c2*v.b[1]+s2*v.b[2];}
 vector<Tab>F(p);
 for(int a=0;a<p;a++)for(int l=0;l<16;l++)for(int j=1;j<n;j++){
  int k=X[j];double u=k<0?0:F[a].x[l][k],v=k<0?0:F[a].y[l][k];
  F[a].x[l][j]=R.x[l][j]+x[a]*u-y[a]*v;
  F[a].y[l][j]=R.y[l][j]+y[a]*u+x[a]*v;
 }
 vector<uint64_t>mm(p);
 for(int a=0;a<p;a++)for(int b=a;b<p;b++){
    double top=node(a,b,n,R,F[a],x[b],y[b],Y,vs,q,w,c2,s2);
    uint64_t z=uint64_t(ceil(top*1e12)+3);
    int d=b-a,dd=(p-d)%p;mm[d]=max(mm[d],z);mm[dd]=max(mm[dd],z);
 }
 uint64_t sum=0,top=0;for(auto x:mm){sum+=x;top=max(top,x);}
 if(!f.good())return 3;
 cout<<"{\"cap\":\""<<(sum+p-1)/p<<"\",\"top\":\""<<top<<"\"}\n";
}
