// finite-difference check of the guided evaluators (extra rows) in __float128
#include "pep_common.hpp"
using namespace pep;
template<class E> void chk(const char*n){ auto e=std::make_unique<E>(); constexpr int N=E::N,M=E::M; Rng g(5); std::vector<Q128> x(N),r(M),rp(M),rm(M),Jv(size_t(M)*N); for(auto&v:x) v=0.5*g.n();
 auto J=reinterpret_cast<Q128(*)[N]>(Jv.data()); e->resjac(x.data(),r.data(),J); double w=0,w2=0; std::vector<Q128> r2(M); e->res(x.data(),r2.data()); for(int k=0;k<M;k++) w2=std::max(w2,double(fabsq(r[k]-r2[k])));
 for(int v=0;v<N;v++){ Q128 h=1e-12; auto y=x; y[v]+=h; e->res(y.data(),rp.data()); y[v]-=2*h; e->res(y.data(),rm.data()); for(int k=0;k<M;k++) w=std::max(w,double(fabsq((rp[k]-rm[k])/(2*h)-J[k][v]))); }
 printf("%s: M=%d N=%d  max|J-FD|=%.2e  max|r(resjac)-r(res)|=%.2e\n",n,M,N,w,w2); }
int main(){ chk<EvalG<Q128,10,4,8,1,4,3>>("P rank1 m=3 10,4,8"); chk<EvalG<Q128,10,5,8,1,3,2>>("P rank1 m=2 10,5,8"); chk<EvalG<Q128,8,2,8,0,2,2>>("P(H) rank1 m=2 8,2,8");
 { Rng g(3); double x[55],t[Param<10,3>::N],y[55]; double th0[Param<10,3>::N]; for(auto&v:th0) v=g.n(); Param<10,3>::tox(th0,x); Param<10,3>::fromx(x,t); Param<10,3>::tox(t,y); double w=0; for(int i=0;i<55;i++) w=std::max(w,std::fabs(x[i]-y[i])); printf("roundtrip x->theta->x: %.1e  (N=%d of %d)\n",w,Param<10,3>::N,55); }
 chk<EvalS<Q128,10,7,8,4,3>>("L type4 10,7,8"); chk<EvalS<Q128,10,7,8,5,3>>("L type5 10,7,8"); chk<EvalS<Q128,10,4,8,6,3>>("L type6 10,4,8"); chk<EvalS<Q128,8,4,7,7,2>>("L type7 8,4,7"); chk<EvalS<Q128,8,4,7,8,2>>("L type8 8,4,7"); chk<EvalS<Q128,8,6,7,3,2>>("L pair 8,6,7"); chk<EvalS<Q128,10,4,8,3,3>>("L pair b3 10,4,8"); chk<EvalS<Q128,8,2,8,2>>("H kappa 8,2,8"); chk<EvalS<Q128,8,4,7,1,2>>("L C2D1 8,4,7"); chk<EvalS<Q128,10,5,8,1,3>>("L C2D1b3 10,5,8"); chk<EvalS<Q128,6,2,7,0>>("H plain 6,2,7"); }
