#include "interface.hpp"
// Differentiate the complete discrete objective, with fixed physical endpoint jets.
template<int S,bool Uniform>void check(Timing mode,Method method){
    Interface<S> op;
    double worst=0;
    for(int m:{1,2,7}){
        auto data=problem<S>(m,mode,3);
        Evaluator<S,true,Uniform> e(data,mode);
        auto value=[&](const Eigen::MatrixXd& x,const Eigen::VectorXd& h){
            if constexpr(!Uniform){
                if(method==FusedD) Fused<S>::generate(e,x,h);
                else e.generate(x,h);
            }else e.generate(x,h);
            e.objective(8);
            return e.value;
        };
        value(data.inner_points,data.durations);
        op.backward(e,method);
        const auto g=e.gradient;
        const auto q=e.points;
        const double total=e.total_gradient;
        auto test=[&](double numeric,double analytic){
            double err=std::abs(numeric-analytic)/std::max(1.,std::abs(analytic));
            if(!std::isfinite(err)||err>3e-5)throw std::runtime_error("centered difference mismatch");
            worst=std::max(worst,err);
        };
        for(int k=0;k<q.size();k++){
            auto x=data.inner_points,y=x;
            double step=2e-5*std::max(1.,std::abs(x.data()[k]));
            x.data()[k]+=step;y.data()[k]-=step;
            double a=value(x,data.durations),b=value(y,data.durations);
            test((a-b)/(2*step),q.data()[k]);
        }
        for(int i=0;i<(Uniform?1:m);i++){
            auto x=data.durations,y=x;
            double step=2e-5*(Uniform?x.sum():x(i));
            if(Uniform){x.array()+=step/m;y.array()-=step/m;}
            else{x(i)+=step;y(i)-=step;}
            double a=value(data.inner_points,x),b=value(data.inner_points,y);
            test((a-b)/(2*step),Uniform?total:g(i));
        }
    }
    std::cout<<S<<','<<name(mode)<<','<<labels[method]<<','<<worst<<'\n';
}
template<int S>void run(){
    check<S,false>(Timing::Nonuniform,Derivative);
    check<S,false>(Timing::Nonuniform,FusedD);
    check<S,false>(Timing::EqualIndependent,Derivative);
    check<S,true>(Timing::UniformTotal,Derivative);
}
int main(){std::cout<<"s,mode,method,max_scaled_fd\n";run<2>();run<3>();run<4>();}
