#ifdef COMPACT_REFERENCE
#include "complete_objective.hpp"
#include <nubs/compact.hpp>
#ifdef BLOCK_REFERENCE
#include "block_thomas.hpp"
template<int S> using Candidate=experiment::BlockTrajectory<S>;
constexpr const char *candidateName="block";
#else
template<int S> using Candidate=nubs::CompactTrajectory<S>;
constexpr const char *candidateName="compact";
#endif
#else
#include "interface.hpp"
#endif
#include "reference_cases.hpp"
template<int S>void test(int ratio,int sample){
    constexpr int p=2*S-1;
    std::mt19937 rng(908+sample);
    std::uniform_real_distribution<double> u(0,1);
    auto data=referenceCase<S>(ratio,sample,rng);
    const int m=data.durations.size();
    truth::Reference ref(data,S);
    Evaluator<S,true> nu(data,Timing::Nonuniform);
    Evaluator<S,false> mi(data,Timing::Nonuniform);
#ifdef COMPACT_REFERENCE
    Evaluator<S,true,false,Candidate<S>> fast(data,Timing::Nonuniform);
    fast.objective(8,1e-3,true,true);
    Error coeff;
    for(int i=0;i<m;i++)for(int j=0;j<=p;j++)for(int d=0;d<3;d++)
        coeff.update((*fast.normalized)[i](j,d),ref.a[i*(p+1)+j][d]);
#else
    Interface<S> iface;
    nu.objective(8);mi.objective(8);iface.prepareD(nu);
    Error v_power,v_der,an,am;
    for(int i=0;i<m;i++){
        if(i+1<m){
            auto old=iface.power(i,nu),vel=iface.velocity(i,nu.times);
            for(int j=0;j<p;j++){
                auto exact=ref.velocity(i,i+1+j);
                for(int d=0;d<3;d++){
                    v_power.update(old(j,d),exact[d]);v_der.update(vel(j,d),exact[d]);
                }
            }
        }
        for(int j=0;j<=p;j++)for(int d=0;d<3;d++){
            an.update((*nu.normalized)[i](j,d),ref.a[i*(p+1)+j][d]);
            am.update(mi.solver.getCoeffs()(i*(p+1)+j,d)*std::pow(mi.times(i),j),ref.a[i*(p+1)+j][d]);
        }
    }
#endif
    for(int mode:{0,1}){
        if(mode==0)ref.full(8);
        else {
            nu.generate(data.inner_points,data.durations);nu.objective(8,0);mi.objective(8,0);
            nu.value=mi.value=0;
            for(int i=0;i<m;i++){
                nu.direct(i)=mi.direct(i)=2*u(rng)-1;
                nu.value+=nu.times(i)*nu.direct(i);mi.value+=mi.times(i)*mi.direct(i);
                for(int j=0;j<=p;j++){
                    for(int d=0;d<3;d++)nu.partials[i](j,d)=2*u(rng)-1;
                    int row=i*(p+1)+j;
                    mi.coeff_partials.row(row)=std::pow(mi.times(i),j)*nu.partials[i].row(j);
                    double term=mi.solver.getCoeffs().row(row).dot(mi.coeff_partials.row(row));
                    mi.direct(i)+=j*term/mi.times(i);
                    nu.value+=(*nu.normalized)[i].row(j).dot(nu.partials[i].row(j));
                    mi.value+=term;
                }
            }
            ref.linear(nu);
        }
#ifdef COMPACT_REFERENCE
        if(mode){
            fast.objective(8,0);
            fast.partials=nu.partials;
            fast.direct=nu.direct;
            fast.value=fast.times.dot(fast.direct);
            for(int i=0;i<m;i++)fast.value+=(*fast.normalized)[i].cwiseProduct(fast.partials[i]).sum();
        }
        fast.backward();
        Error point,time,cost;
        cost.update(fast.value,ref.cost);
        for(int i=0;i<m;i++){
            time.update(fast.gradient(i),ref.gt[i]);
            if(i+1<m)for(int d=0;d<3;d++)point.update(fast.points(i,d),ref.q[i][d]);
        }
        std::cout<<S<<','<<ratio<<','<<sample<<','<<m<<','<<(mode?"linear":"full")<<","<<candidateName<<","
            <<cost.worst<<','<<point.worst<<','<<time.worst<<','<<time.peak/time.scale
            <<','<<time.peak<<','<<coeff.worst<<','<<fast.solver.usesFallback()<<'\n';
#else
        for(auto method:{Original,Power,Derivative,Minco,Hybrid,FusedD}){
            if(method==FusedD){
                // The fused forward is tested separately from the shared-forward comparison.
                auto old=nu.partials;auto linear_time=nu.direct;
                Fused<S>::generate(nu,data.inner_points,data.durations);
                nu.objective(8,mode==0?1e-3:0);
                if(mode){
                    nu.partials=old;nu.value=0;
                    for(int i=0;i<m;i++){
                        nu.direct(i)=linear_time(i);
                        nu.value+=nu.times(i)*nu.direct(i)+nu.partials[i].cwiseProduct((*nu.normalized)[i]).sum();
                    }
                }
            }
            if(method==Minco)mi.backward();else iface.backward(nu,method);
            const auto& q=method==Minco?mi.points:nu.points;
            const auto& g=method==Minco?mi.gradient:nu.gradient;
            Error point,time,cost;
            cost.update(method==Minco?mi.value:nu.value,ref.cost);
            for(int i=0;i<m;i++){
                time.update(g(i),ref.gt[i]);
                if(i+1<m)for(int d=0;d<3;d++)point.update(q(i,d),ref.q[i][d]);
            }
            Error coeff=method==Minco?am:an;
            Error speed=v_der;
            if(method==FusedD){
                coeff={};speed={};
                for(int i=0;i<m;i++){
                    for(int j=0;j<=p;j++)for(int d=0;d<3;d++)
                        coeff.update((*nu.normalized)[i](j,d),ref.a[i*(p+1)+j][d]);
                    if(i+1<m){
                        auto v=iface.velocity(i,nu.times);
                        for(int j=0;j<p;j++){
                            auto exact=ref.velocity(i,i+1+j);
                            for(int d=0;d<3;d++)speed.update(v(j,d),exact[d]);
                        }
                    }
                }
            }
            std::cout<<S<<','<<ratio<<','<<sample<<','<<m<<','<<(mode?"linear":"full")<<','<<labels[method]
                <<','<<cost.worst<<','<<point.worst<<','<<time.worst<<','<<time.peak/time.scale
                <<','<<time.peak<<','<<coeff.worst<<','<<v_power.worst<<','<<speed.worst<<'\n';
        }
#endif
    }
}
int main(int argc,char**argv){
#ifdef COMPACT_REFERENCE
    std::cout<<std::setprecision(15)<<"s,ratio,case,pieces,objective,method,cost,q,t,t_relative_inf,t_abs,coeff,fallback\n";
#else
    std::cout<<std::setprecision(15)<<"s,ratio,case,pieces,objective,method,cost,q,t,t_relative_inf,t_abs,coeff,power_velocity,derivative_velocity\n";
#endif
    for(int ratio:{1,3,10,100,1000})for(int j=0;j<(argc>1?std::atoi(argv[1]):46);j++){
        test<2>(ratio,j);test<3>(ratio,j);test<4>(ratio,j);
    }
}
