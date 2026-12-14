#pragma once
#include "complete_objective.hpp"
#include "fused.hpp"

enum Method { Original, Power, Derivative, Balanced, Minco, FusedD, Hybrid };
constexpr const char* labels[]={"nubs","power","derivative","balanced","minco","fused_d","hybrid"};

template<int S> struct Interface {
    static constexpr int P=2*S-1;
    using Row=Eigen::RowVector3d;
    using Block=Eigen::Matrix<double,P+1,3>;
    using Shared=Eigen::Matrix<double,P,3>;
    std::vector<Block> z;
    std::vector<Shared> prefix;
    Eigen::MatrixX3d lambda,d;
    Eigen::VectorXd pad;
    // Each derivative control has p-1 blossom arguments. Use sums of local
    // durations for knot distances, also at repeated endpoint knots.
    template<class Eval> void prepareD(const Eval& e) {
        const int m=e.times.size();
        const auto& c=e.solver.getControlPoints();
        pad.setZero(m+2*P);
        pad.segment(P,m)=e.times;
        d.resize(m+P-1,3);
        for(int k=0;k<m+P-1;k++){
            double width=0;
            for(int a=1;a<=P;a++)width+=pad(k+a);
            d.row(k)=(P/width)*(c.row(k+1)-c.row(k));
        }
    }
    // For each omitted knot r, march through all p-tuples containing r.
    // Relative distances are accumulated away from r, so neither denominator
    // is a subtraction of two large cumulative timestamps.
    template<int J> inline void omitted(Shared& out,int L,double left,double right) const {
        // The right side has one extra term. Positive sums
        // always contain the current span. No subtraction of distant knots.
        const int r=L-J, b=L+1+J;
        left+=pad(r);right+=pad(b-1);
        Row lo=d.row(r-1),hi=d.row(b-P-1);
        out.row(P-J-2)+=lo;
        out.row(J)+=hi;
        double denL[P],denR[P],l=left,h=right;
        for(int n=0;n<P-J-2;n++){
            l+=pad(L+1+n);
            denL[n]=l;denR[n]=h;h+=pad(L-1-n);
        }
        const int first=L-(P-J-2);
        double a=0,c=pad(first+P-1);
        hi=d.row(first-1)+(c/h)*(d.row(first-1)-hi);
        out.row(J+1)+=hi;
        for(int n=P-J-3;n>=0;n--){
            int j=L-P+1+n,k=L-n;
            a+=pad(j+1);c+=pad(k+P-1);
            lo=d.row(j)+(a/denL[n])*(d.row(j)-lo);
            hi=d.row(k-1)+(c/denR[n])*(d.row(k-1)-hi);
            out.row(n)+=lo;
            out.row(P-1-n)+=hi;
        }
        if constexpr(J<P-2)omitted<J+1>(out,L,left,right);
    }
    Shared velocity(int i,const Eigen::VectorXd&) const {
        Shared out=Shared::Zero();
        omitted<0>(out,i+P,0,0);
        out.row(P-1)+=d.row(i+P-1);
        return out/P;
    }
    template<class Eval> Shared power(int i,const Eval& e) const {
        const auto& u=e.solver.getKnots();
        const auto& a=*e.normalized;
        const double inv=1/e.times(i);
        double sym[P]={1};
        for(int k=2;k<=P;k++){
            const double v=(u(i+k)-u(i+P))*inv;
            for(int r=k-1;r>0;r--)sym[r]+=v*sym[r-1];
        }
        Row coeff[P]; double scale=1;
        for(int r=0;r<P;r++){
            coeff[r]=((r+1)*scale*inv)*a[i].row(r+1);
            scale*=(r+1.0)/(P-r);
        }
        Shared out;
        for(int j=0;j<P;j++){
            Row v=coeff[0];
            const int k=i+1+j;
            const double plus=(u(k+P)-u(i+P))*inv,minus=(u(k+1)-u(i+P))*inv;
            double last=1,old=1;
            for(int r=1;r<P;r++){
                double temp=sym[r]+plus*old; old=sym[r];
                last=temp-minus*last; sym[r]=last;
                v+=temp*coeff[r];
            }
            out.row(j)=v;
        }
        return out;
    }
    static bool risky(const Eigen::VectorXd& t){
        // Conservative engineering guard, not an a priori error bound.
        const double ratio=t.maxCoeff()/t.minCoeff();
        return std::pow(ratio,S-1)>1/std::sqrt(std::numeric_limits<double>::epsilon());
    }
    template<class Eval> void backward(Eval& e,Method method){
        if(method==Original || (method==Hybrid && risky(e.times))){e.backward(); return;}
        if constexpr(std::is_same_v<typename Eval::Nubs,nubs::UniformNUBSTrajectoryT<3,S>>)
            e.solver.ensureFullSystemFactorized();
        int m=e.times.size(),n=m+P;
        const auto& a=*e.normalized;
        auto &A=e.solver.A;
        if(method!=Power)prepareD(e);
        z.resize(m);
        lambda.setZero(n,3);
        for(int i=0;i<m;i++){
            z[i].noalias()=e.solver.polynomial_cache_.extraction_[i].transpose()*e.partials[i];
            lambda.template middleRows<P+1>(i)+=z[i];
        }
        A.solveAdj(lambda);
        e.points=lambda.middleRows(S,m-1);
        e.gradient=e.direct;
        for(int r=0;r<S;r++)
            for(int k=0;k<=r;k++){
                z.front().row(k)-=A.originalCoefficient(r,k)*lambda.row(r);
                z.back().row(P-k)-=A.originalCoefficient(n-1-r,n-1-k)*lambda.row(n-1-r);
            }
        for(int i=1;i<m;i++)
            for(int j=0;j<P;j++)z[i].row(j)-=A.originalCoefficient(S+i-1,i+j)*lambda.row(S+i-1);
        for(int r=0;r<S;r++){
            Row v=Row::Zero();
            for(int k=P;k>r;--k){
                double scale=1;
                for(int l=0;l<=r;l++)scale*=(k-l)/e.times(m-1);
                v+=scale*a[m-1].row(k);
            }
            e.gradient(m-1)-=lambda.row(n-1-r).dot(v);
        }
        prefix.resize(m-1);
        Block work=z.front();
        for(int i=0;i<m-1;i++){
            prefix[i]=work.template bottomRows<P>();
            work=z[i+1];
            work.template topRows<P>()+=prefix[i];
        }
        if(method==Balanced){
            work=z.back();
            for(int i=m-2;i>=0;i--){
                for(int j=0;j<P;j++)
                    if(work.row(j).squaredNorm()<prefix[i].row(j).squaredNorm())
                        prefix[i].row(j)=-work.row(j);
                Block next=z[i];
                next.template bottomRows<P>()+=work.template topRows<P>();
                work=next;
            }
        }
        for(int i=0;i<m;i++){
            double dilate=0;
            for(int r=1;r<=P;r++)dilate+=r*e.partials[i].row(r).dot(a[i].row(r));
            e.gradient(i)+=dilate/e.times(i);
            if(i+1<m){
                Shared v=method==Power?power(i,e):velocity(i,e.times);
                e.gradient(i)-=prefix[i].cwiseProduct(v).sum();
            }
        }
        e.gradient+=e.energy_times;
        e.points+=e.energy_points;
        e.total_gradient=e.mode==Timing::UniformTotal?e.gradient.mean():0.0;
    }
};
