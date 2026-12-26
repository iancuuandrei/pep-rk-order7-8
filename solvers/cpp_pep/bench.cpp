// micro-benchmark of the kernels (single thread)
#include <chrono>
#include "pep_common.hpp"
using namespace pep;
constexpr int S=PS,P=PP,Q=PQ;
using EV=EvalS<V8,S,P,Q>;
constexpr int N=EV::N,M=EV::M;
struct alignas(64) W{ EV ev; V8 x[N],r[M],J[M][N],H[tri_size(N)],L[tri_size(N)],d[N],g[N],dx[N]; };
template<class F> double tm(const char* n,F f,int rep=400){
  double best=1e9,sum=0; const int C=20;
  for(int c=0;c<rep;c++){ auto t=std::chrono::steady_clock::now(); for(int i=0;i<C;i++) f();
    double s=std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count()/C*1e6; best=std::min(best,s); sum+=s; }
  printf("  %-22s min %8.2f  mean %8.2f us / 8 lanes\n",n,best,sum/rep); return best;}
int main(){ auto w=std::make_unique<W>(); Rng g(3); for(int i=0;i<N;i++) for(int l=0;l<8;l++) w->x[i][l]=0.4*g.n();
  printf("PEP(%d,%d,%d) n=%d m=%d\n",S,P,Q,N,M);
  double t=0;
  tm("residual",[&]{w->ev.res(w->x,w->r);});
  t+=tm("residual+jacobian",[&]{w->ev.resjac(w->x,w->r,w->J);});
  t+=tm("J^T J",[&]{syrk<V8,M,N>(w->J,w->H);});
  for(int i=0;i<N;i++) w->d[i]=bc<V8>(1e-3), w->g[i]=bc<V8>(1.0);
  t+=tm("LDL^T",[&]{ldlt<V8,N>(w->H,w->d,w->L,bc<V8>(1e-14));});
  t+=tm("solve",[&]{ldlt_solve<V8,N>(w->L,w->g,w->dx);});
  printf("  => %.0f LM iterations/s/thread (1 trial)\n",8e6/t);
}
