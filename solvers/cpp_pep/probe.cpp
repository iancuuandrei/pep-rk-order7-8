// probe: read points "val x0 x1 ..." from a near_*.txt file, polish in __float128 for many iterations, print geometry
#include <fstream>
#include <sstream>
#include "pep_common.hpp"
using namespace pep;
constexpr int S=PS,P=PP,Q=PQ;
using E=EvalS<Q128,S,P,Q>; using Er=EvalR<Q128,S,P,Q>;
constexpr int N=E::N,NA=E::NA;
int main(int argc,char**argv){
  std::ifstream f(argv[1]); int maxn=argc>2?atoi(argv[2]):8, iters=argc>3?atoi(argv[3]):300; std::string line; int k=0;
  auto ev=std::make_unique<E>(); auto er=std::make_unique<Er>(); ErrNorm<S,P,Q> en;
  while(std::getline(f,line)&&k<maxn){ std::istringstream is(line); double c; is>>c; std::vector<Q128> x(N); for(auto&v:x){double d;is>>d;v=d;}
    std::vector<Q128> r(Er::M);
    double c1=lm_polish<Q128,E>(*ev,x.data(),20,1e-33), c2=lm_polish<Q128,E>(*ev,x.data(),iters,1e-33);
    er->res(x.data(),r.data()); Q128 mx=0; for(auto&v:r) if(fabsq(v)>mx) mx=fabsq(v);
    double xd[N]; for(int i=0;i<N;i++) xd[i]=double(x[i]);
    std::vector<double> sv(N); int dim=solution_dim<S,P,Q>(xd,sv.data(),1e-7); Metrics m=metrics<S,P,Q>(xd,&en);
    printf("#%d start %.2e -> 20it %.2e -> +%dit %.2e  ref_res_max %.2e  dim(1e-7)=%d maxc=%.3f I/s=%.4f Epep=%.2e Ecl=%.2e\n   sv tail:",k,c,c1,iters,c2,double(mx),dim,m.max_coeff(),m.istab_s,m.e_pep,m.e_cl);
    for(int i=std::max(0,N-8);i<N;i++) printf(" %.1e",sv[i]);
    printf("\n   c:"); for(int i=0;i<S;i++){double s=0;for(int j=0;j<i;j++)s+=xd[ia(i,j)];printf(" %.6f",s);} printf("\n   b:"); for(int i=0;i<S;i++) printf(" %.6f",xd[NA+i]); printf("\n");
    if(argc>4){ for(int i=1;i<S;i++){ printf("   A%d:",i+1); for(int j=0;j<i;j++) printf(" %.8f",xd[ia(i,j)]); printf("\n"); } }
    k++; }
}
