#pragma once
// Same clamped solve and residual as the library. Reuse extraction row zero for
// each interior interpolation condition instead of evaluating the basis twice.
template<int S> struct Fused {
    static constexpr int P=2*S-1;
    using Extraction=Eigen::Matrix<double,P+1,P+1>;
    using Knots=std::array<double,2*P+1>;
    template<int D, int J>
    static inline __attribute__((always_inline)) void split(Extraction& map, const Knots& z, double h) {
        constexpr int p=P, n=p-D+1+J;
        const double inv=1.0/(z[n+D]-z[n]);
        const double a=-z[n]*inv, b=h*inv, c=z[n+D]*inv;
        for(int k=D;k>=0;--k){
            const double v=k<D?map(k,n):0.0, u=k?map(k-1,n):0.0;
            if(J==0) map(k,n-1)=c*v-b*u;
            else map(k,n-1)+=c*v-b*u;
            map(k,n)=a*v+b*u;
        }
        if constexpr (J+1<D) split<D,J+1>(map,z,h);
        else if constexpr (D<P) split<D+1,0>(map,z,h);
    }
    static inline void fastMap(Extraction &map, const Eigen::VectorXd &times,int i){
        Knots z{};
        for(int j=1;j<=P;j++){
            z[P+j]=z[P+j-1]+(i+j-1<times.size()?times(i+j-1):0);
            z[P-j]=z[P-j+1]-(i-j>=0?times(i-j):0);
        }
        map(0,P)=1.0;
        split<1,0>(map,z,times(i));
    }
    template<class E> static void generate(E& e,const Eigen::MatrixXd& q,const Eigen::VectorXd& t){
        auto& tr=e.solver;
        tr.validateGenerateInputs(q,e.head,e.tail,t);
        const int m=t.size(),n=m+P;
        tr.N_c=n;
        tr.durations_=e.times=t;
        tr.knots=tr.generateKnots(t,n);
        auto& cache=tr.polynomial_cache_;
        cache.invalidate();
        cache.extraction_.resize(m);
        cache.coefficients_.resize(m);
        cache.extraction_times_=t;
        cache.extraction_degree_=P;
        tr.A.create(n,S-1,S-1);
        for(int i=0;i<m;i++){
            auto& Emap=cache.extraction_[i];
            fastMap(Emap,t,i);
            if(i)for(int j=0;j<P;j++)tr.A(S+i-1,i+j)=Emap(0,j);
        }
        Extraction jet;
        tr.dersBasisFunsFixed(S-1,P,0,tr.knots,jet);
        for(int r=0;r<S;r++)tr.setSystemRow(tr.A,r,0,r,jet);
        tr.dersBasisFunsFixed(S-1,n-1,tr.knots(n),tr.knots,jet);
        for(int r=0;r<S;r++)tr.setSystemRow(tr.A,n-1-r,m-1,r,jet);
        Eigen::MatrixX3d rhs(n,3);
        for(int r=0;r<S;r++){
            rhs.row(r)=e.head.col(r).transpose();
            rhs.row(n-1-r)=e.tail.col(r).transpose();
        }
        rhs.middleRows(S,m-1)=q;
        tr.control_points=rhs;
        tr.A.factorizeClamped(S);
        tr.A.solve(tr.control_points);
        tr.last_linear_solve_relative_residual_=tr.A.relativeResidualInfinityNorm(tr.control_points,rhs);
        e.controls=tr.control_points;
        for(int i=0;i<m;i++)cache.coefficients_[i].noalias()=
            cache.extraction_[i]*tr.control_points.template middleRows<P+1>(i);
        cache.valid_=true;
    }
};
