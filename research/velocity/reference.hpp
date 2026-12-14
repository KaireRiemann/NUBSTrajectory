#pragma once
#include <boost/multiprecision/cpp_dec_float.hpp>
#include <array>
#include <vector>
#include <stdexcept>
namespace truth {
#ifndef DIGITS
#define DIGITS 100
#endif
using R=boost::multiprecision::number<boost::multiprecision::cpp_dec_float<DIGITS>,boost::multiprecision::et_off>;
using V=std::array<R,3>;
using Mat=std::vector<std::vector<R>>;
using Rows=std::vector<V>;
inline R dot(const V& a,const V& b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
inline void add(V& a,const V& b,const R& k){for(int l=0;l<3;l++)a[l]+=k*b[l];}
inline R ff(int k,int r){R a=1;for(int j=0;j<r;j++)a*=k-j;return a;}
inline Rows solve(Mat a,Rows b){
    int n=a.size();
    for(int i=0;i<n;i++){
        int pivot=i;
        for(int j=i+1;j<n;j++)if(abs(a[j][i])>abs(a[pivot][i]))pivot=j;
        if(a[pivot][i]==0)throw std::runtime_error("singular reference");
        std::swap(a[i],a[pivot]);std::swap(b[i],b[pivot]);
        for(int j=i+1;j<n;j++)if(a[j][i]!=0){
            R w=-a[j][i]/a[i][i];
            for(int k=i+1;k<n;k++)if(a[i][k]!=0)a[j][k]+=w*a[i][k];
            add(b[j],b[i],w);
        }
    }
    for(int i=n-1;i>=0;i--){
        for(int j=i+1;j<n;j++)if(a[i][j]!=0)add(b[i],b[j],-a[i][j]);
        for(auto& x:b[i])x/=a[i][i];
    }
    return b;
}
// Independent normalized power system. Each endpoint derivative row stores
// its physical duration derivative via term.r / h, including both sides.
struct Term{int row,i,r,sign;bool right;};
struct Reference {
    int s,m,p,k,n;
    std::vector<R> h,u,gt;
    Mat A;
    Rows a,g,q;
    std::vector<Term> terms;
    R cost=0;
    void put(int row,int i,int r,int sign,bool right){
        terms.push_back({row,i,r,sign,right});
        for(int j=r;j<=(right?p:r);j++)A[row][i*k+j]=sign*ff(j,r)/pow(h[i],r);
    }
    template<class Data> Reference(const Data& data,int order):
        s(order),m(data.durations.size()),p(2*s-1),k(p+1),n(k*m),
        h(m),u(m+2*p+1),gt(m),A(n,std::vector<R>(n)),g(n),q(m-1){
        Rows b(n);
        for(int i=0;i<m;i++){h[i]=data.durations(i);u[i+p+1]=u[i+p]+h[i];}
        for(int i=m+p+1;i<=m+2*p;i++)u[i]=u[m+p];
        for(int r=0;r<s;r++){
            put(r,0,r,1,false);put(n-s+r,m-1,r,1,true);
            for(int l=0;l<3;l++){b[r][l]=data.head_state(l,r);b[n-s+r][l]=data.tail_state(l,r);}
        }
        for(int i=0;i<m-1;i++){
            int row=s+i*k;
            put(row,i,0,1,true);
            for(int l=0;l<3;l++)b[row][l]=data.inner_points(i,l);
            for(int r=0;r<p;r++){put(row+r+1,i,r,1,true);put(row+r+1,i+1,r,-1,false);}
        }
        a=solve(A,b);
    }
    V velocity(int i,int index)const{
        // Direct elementary symmetric sums in high precision, no sliding update.
        std::vector<R> sym(k);sym[0]=1;
        for(int j=1;j<=p;j++){
            R z=(u[index+j]-u[p+i])/h[i];
            for(int r=j;r>=1;r--)sym[r]+=z*sym[r-1];
        }
        V v{};R invbin=1;
        for(int r=0;r<p;r++){
            add(v,a[k*i+r+1],(r+1)*invbin*sym[r]/h[i]);
            invbin*=R(r+1)/(p-r);
        }
        return v;
    }
    void zero(){cost=0;g.assign(n,V{});gt.assign(m,0);}
    void backward(){
        Mat at=A;
        for(int i=0;i<n;i++)for(int j=0;j<i;j++)std::swap(at[i][j],at[j][i]);
        Rows l=solve(at,g);
        for(int i=0;i<m-1;i++)q[i]=l[s+i*k];
        for(auto t:terms)if(t.r){
            V x{};
            for(int j=t.r;j<=(t.right?p:t.r);j++)add(x,a[t.i*k+j],A[t.row][t.i*k+j]);
            gt[t.i]+=t.r*dot(l[t.row],x)/h[t.i];
        }
    }
    template<class E>void linear(const E& e){
        zero();
        for(int i=0;i<m;i++){
            gt[i]=e.direct(i);cost+=gt[i]*h[i];
            for(int r=0;r<k;r++){
                for(int l=0;l<3;l++)g[i*k+r][l]=e.partials[i](r,l);
                cost+=dot(g[i*k+r],a[i*k+r]);
            }
        }
        backward();
    }
    void full(int samples){
        zero();
        R start=0;
        for(int i=0;i<m;i++){
            const R dt=h[i];
            cost+=R("0.03")*dt;gt[i]+=R("0.03");
            // Integral in the power basis, independent of solver energy APIs.
            for(int j=s;j<=p;j++)for(int l=s;l<=p;l++){
                R w=R("0.001")*ff(j,s)*ff(l,s)*pow(dt,1-2*s)/(j+l-2*s+1);
                R term=w*dot(a[i*k+j],a[i*k+l]);
                cost+=term;gt[i]+=(1-2*s)*term/dt;
                add(g[i*k+j],a[i*k+l],2*w);
            }
            for(int j=0;j<=samples;j++){
                R t=R(j)/samples,time=start+t*dt,w=(j==0||j==samples?R("0.5"):R(1))/samples;
                V x[3]{},dx[3]{};
                for(int r=0;r<3;r++)for(int l=r;l<=p;l++)
                    add(x[r],a[i*k+l],ff(l,r)*pow(t,l-r)/pow(dt,r));
                V target{sin(time),cos(R("0.3")*time),R("0.1")*time};
                V rate{cos(time),-R("0.3")*sin(R("0.3")*time),R("0.1")};
                V err=x[0],off=x[0];add(err,target,-1);
                for(auto& v:off)v-=R("0.5");
                R local=dot(err,err);add(dx[0],err,2);
                for(int r=1;r<=2;r++){
                    R norm=dot(x[r],x[r]),c=r==1?R("0.05"):R("0.002");
                    R v=norm-(r==1?4:9),rho=r==1?R("0.002"):R("0.00002");
                    local+=c*norm;add(dx[r],x[r],2*c);
                    if(v>0){local+=rho*v*v*v;add(dx[r],x[r],6*rho*v*v);}
                }
                R v=1-dot(off,off);
                if(v>0){local+=R("0.3")*v*v*v;add(dx[0],off,-R("1.8")*v*v);}
                R ft=-2*dt*w*dot(err,rate);
                for(int b=0;b<i;b++)gt[b]+=ft;
                gt[i]+=t*ft+w*local;cost+=dt*w*local;
                for(int r=0;r<3;r++){
                    gt[i]-=w*r*dot(x[r],dx[r]);
                    for(int l=r;l<=p;l++)add(g[i*k+l],dx[r],dt*w*ff(l,r)*pow(t,l-r)/pow(dt,r));
                }
            }
            start+=dt;
        }
        backward();
    }
};
}
