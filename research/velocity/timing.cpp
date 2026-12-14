#include "median_time.hpp"
#include "interface.hpp"
template<int S,bool Uniform> void measure(Timing mode,int m,int samples,int repeats,double ratio){
    auto data=problem<S>(m,mode,ratio);
    Evaluator<S,true,Uniform> nu(data,mode);
    Evaluator<S,false> mi(data,mode);
    Interface<S> op;
    auto q=data.inner_points;
    auto t=data.durations;
    std::vector<Method> methods{Original,Power,Derivative,Minco};
    if constexpr(!Uniform)methods.push_back(FusedD);
    for(int stage=0;stage<3;stage++){
        std::rotate(methods.begin(),methods.begin()+1,methods.end());
        for(auto method:methods){
            auto bench=[&](auto& e){
                auto reverse=[&](){
                    if constexpr(std::is_same_v<std::decay_t<decltype(e)>,Evaluator<S,false>>)e.backward();
                    else op.backward(e,method);
                };
                auto generate=[&](const Eigen::MatrixXd& x,const Eigen::VectorXd& h){
                    if constexpr(std::is_same_v<std::decay_t<decltype(e)>,Evaluator<S,true,false>>){
                        if(method==FusedD){Fused<S>::generate(e,x,h);return;}
                    }
                    e.generate(x,h);
                };
                generate(data.inner_points,data.durations);e.objective(samples);reverse();
                if(!e.gradient.allFinite()||!e.points.allFinite())throw std::runtime_error("invalid gradient");
                if(stage==0 && method!=Minco){
                    mi.generate(data.inner_points,data.durations);mi.objective(samples);mi.backward();
                    if(ratio<=10&&(scaledError(mi.points,e.points)>2e-5||scaledError(mi.gradient,e.gradient)>2e-5))
                        throw std::runtime_error("matched-input comparison failed");
                }
                return nubs_test::medianTime(repeats,[&](int j){
                    if(stage==2){
                        q=data.inner_points.array()+1e-3*(j%5);
                        for(int i=0;i<m;i++)t(i)=data.durations(i)*(1+1e-3*((j+(mode==Timing::Nonuniform?i:0))%5));
                        generate(q,t);
                    }
                    if(stage)e.objective(samples);
                    reverse();
                    return e.checksum();
                });
            };
            double elapsed=method==Minco?bench(mi):bench(nu);
            std::cout<<S<<','<<m<<','<<samples<<','<<name(mode)<<','<<ratio<<','<<labels[method]<<','
                     <<(stage==0?"backward":stage==1?"objective_backward":"complete")<<','<<repeats<<','<<elapsed<<'\n';
        }
    }
}
template<int S>void run(int repeats){
    for(int m:{8,32,64,256})for(int samples:{8,32}){
        measure<S,false>(Timing::Nonuniform,m,samples,repeats,10);
        measure<S,true>(Timing::UniformTotal,m,samples,repeats,1);
        if(m==64&&samples==8){
            measure<S,false>(Timing::EqualIndependent,m,samples,repeats,1);
            measure<S,false>(Timing::Nonuniform,m,samples,repeats,1000);
        }
    }
}
int main(int argc,char**argv){
    int n=argc>1?std::max(1,std::atoi(argv[1])):50;
    std::cout<<std::setprecision(10)<<"s,m,intervals,timing,ratio,method,phase,repeats,us\n";
    if(argc>2){
        for(int r=0;r<9;r++){
            measure<2,false>(Timing::Nonuniform,64,8,n,10);
            measure<3,false>(Timing::Nonuniform,64,8,n,10);
            measure<4,false>(Timing::Nonuniform,64,8,n,10);
        }
    }else{run<2>(n);run<3>(n);run<4>(n);}
}
