#include "interface.hpp"
template<int S>void stress(){
  std::mt19937 rng(9);
  std::uniform_real_distribution<double> u(0,1);
  for(double ratio: {1.,3.,10.,100.,1000.}){
    double worst[3]={},vmax=0;int count[3]={};
    Interface<S> probe;
    for(int j=0;j<100;j++){
      int m=1+j%33;
      auto data = nubs_test::makeRandomProblem<3>(S,m,8881+j);
      for(int i=0;i<m;i++)data.durations[i]=std::pow(ratio,(j%2?u(rng):double(i%2))-0.5);
      Evaluator<S,true,false> e(data,Timing::Nonuniform);
      e.objective(8,0.0);
      for(auto &x:e.partials)x.setRandom();
      e.direct.setRandom();
      e.backward();const Eigen::VectorXd g=e.gradient;
      for(auto method:{Power,Derivative,Balanced}){
          probe.backward(e,method);
          double err=scaledError(e.gradient,g);
          worst[method-1]=std::max(worst[method-1],err);
          count[method-1]+=err>1e-6;
      }
      for(int i=0;i<m-1;i++)vmax=std::max(vmax,scaledError(probe.power(i,e),probe.velocity(i,e.times)));
    }
    std::cout<<S<<','<<ratio<<','<<vmax;
    for(int j=0;j<3;j++)std::cout<<','<<worst[j]<<','<<count[j];
    std::cout<<std::endl;
  }
}
int main(){std::cout<<"s,ratio,velocity_disagreement,power_max,power_bad,derivative_max,derivative_bad,balanced_max,balanced_bad\n";stress<2>();stress<3>();stress<4>();}
