#include <cstdlib>
#include <cmath>
#include <numeric>
#include <cstdio>
#include <vector>
using namespace std;
int main(int argc,char**argv){
 if(argc!=2 || atoi(argv[1])<2) return 1;
 int N=atoi(argv[1]);
 vector<vector<double>> D(N+1);
 #pragma omp parallel for schedule(dynamic)
 for(int b=1;b<=N;b++){
 D[b].resize(b);
 vector<double> p(b);
 for(int r=1;r<=b;r++){
 double x=1.*r/b,y=0;
 for(int k=0;k<15;k++){y-=1/x;x++;}
 double t=1/(x*x);
 y+=log(x)-.5/x-t*(1./12-t*(1./120-t*(1./252-t*(1./240-t/132))));
 p[r%b]=-y/b;
 }
 for(int a=1;a<=b/2;a++)if(gcd(a,b)==1){
 double s=0;int k=0;
 for(int r=0;r<b;r++){s+=p[r]*(k-0.5*(b-1));k+=a;k-=(k>=b)*b;}
 D[b][a]=s/b;D[b][b-a]=-s/b+log(b)/b;
 }
 }
 auto d=[&](int a,int b){int g=gcd(a,b);return D[b/g][(a%b)/g];};
 for(int i=2;i<=N;i++)for(int j=2;j<=i;j++){
 int g=gcd(i,j); double u=log(i),v=log(j);
 double x=(d(1,i)-d(j,i))/j+(d(1,j)-d(i,j))/i+((i+g-2)*v/2+(j+g-2)*u/2-g*log(g))/(i*j);
 fwrite(&x,8,1,stdout);
 }
}
