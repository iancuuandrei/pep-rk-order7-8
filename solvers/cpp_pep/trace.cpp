// trace: from a start point (argv[1]: file with "val x..." line number argv[2]) follow LM in __float128 and print |r|, max|x|, min c-gap
#include <fstream>
#include <sstream>
#include "pep_common.hpp"
using namespace pep;
constexpr int S=PS,P=PP,Q=PQ;
using E=EvalS<Q128,S,P,Q>;
constexpr int N=E::N,NA=E::NA;
int main(int argc,char**argv){
  std::ifstream f(argv[1]); int want=atoi(argv[2]), rounds=argc>3?atoi(argv[3]):30, per=argc>4?atoi(argv[4]):10; std::string line;
  for(int k=0;k<=want;k++) if(!std::getline(f,line)) return 1;
  std::istringstream is(line); double c; is>>c; std::vector<Q128> x(N); for(auto&v:x){double d;is>>d;v=d;}
  auto ev=std::make_unique<E>();
  for(int k=0;k<rounds;k++){ double xd[N]; for(int i=0;i<N;i++) xd[i]=double(x[i]);
    std::vector<double> sv(N); solution_dim<S,P,Q>(xd,sv.data()); Metrics m=metrics<S,P,Q>(xd,nullptr);
    double cs[S]; for(int i=0;i<S;i++){cs[i]=0;for(int j=0;j<i;j++)cs[i]+=xd[ia(i,j)];}
    double gap=1e9; int gi=0,gj=0; for(int i=0;i<S;i++)for(int j=0;j<i;j++) if(fabs(cs[i]-cs[j])<gap) gap=fabs(cs[i]-cs[j]),gi=i,gj=j;
    double cc=argc>5&&k?watchdog_polish<Q128,E>(*ev,x.data(),per,1e-33,atoi(argv[5]),argc>6):lm_polish<Q128,E>(*ev,x.data(),k?per:0,1e-33);
    printf("round %3d |r|=%.3e maxA=%.4g maxb=%.4g min|ci-cj|=%.3e (%d,%d) sv:",k,cc,m.maxA,m.maxb,gap,gj+1,gi+1); for(int i=std::max(0,N-9);i<N;i++) printf(" %.0e",sv[i]); printf("\n"); if(cc<1e-32) break; }
}
