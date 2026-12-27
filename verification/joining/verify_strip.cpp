// Independent fixed-point interval checker for periodic strips.
// Input entirely untrusted. Standard c++17 with __int128. No floating point.
#include <algorithm>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using I=long long;
using W=__int128;
constexpr I U=100000000, B=1000000000, F=100000000000000LL;
constexpr int R=12;
void check(bool b){ if (!b) throw runtime_error("strip check"); }
I root(I r,I D){ // floor F sqrt(r)/(2 sqrt(D))
    I lo=0,hi=F;
    while(hi-lo>1){
        I t=(hi+lo)/2;
        if(W(4)*D*t*t<=W(F)*F*r)lo=t;else hi=t;
    }
    return lo;
}
// |dx_exact - dx/U|,|dy_exact - dy/U| <= 32/U.
// Precondition |dx|, |dy| <= R*U.
I potential(I dx,I dy){
    I x=abs(dx), y=abs(dy);
    I s=x*x+y*y, err=64*(x+y)+2048;
    check(s-err>=U*U*7/10);
    I l=(W(1019905040)*U*U)/(s+err);
    I u=(W(1019905041)*U*U)/(s-err)+1;
    I q0=W(l)*l*l/(B*B);
    I q1=W(u)*u*u/(B*B)+1;
    I v=max(abs(q0-B),abs(q1-B));
    return (v*v+B-1)/B-B;
}
struct Atom{I x,y;bool free;};
I number(const string &s){
    check(s.size()>0&&s.size()<12);
    size_t i=(s[0]=='-');
    check(i<s.size());
    for(;i<s.size();++i)check(s[i]>='0'&&s[i]<='9');
    return stoll(s);
}
int main(){
    ios::sync_with_stdio(false);
    I m,n,N,tx,ty;
    while(cin>>m){
        check(bool(cin>>n>>N>>tx>>ty));
        check(1<=n&&n<m&&m<=500&&gcd(m,n)==1);
        check(1<=N&&N<=10000&&-5000000<=ty&&ty<=5000000&&-550000000<=tx&&tx<=550000000);
        I D=m*m+m*n+n*n;check(D<=250000);
        I A=root(1,D),C=root(3,D);
        I P=(2*D*A)/(F/U);
        check(P>26*U/10);
        I j=0;
        while((m*j+1)%n!=0)++j;
        I i=(m*j+1)/n;
        I step=((2*m+n)*i+(m+2*n)*j)%(2*D);
        vector<Atom> all;
        I bot=-1000*U,top=1000*U;
        // 17 extra units of height suffice if the explicit endpoint checks pass.
        I M=N+20*(P/U+2);
        for(I k=0;k<=M;k++)for(int sign:{-1,1}){
            I dx=0,dy=0;
            if(k<N){
                string u,v; check(bool(cin>>u));
                if(u=="X")continue;
                check(bool(cin>>v));dx=number(u);dy=number(v);
                check(abs(dx)<=5000000&&abs(dy)<=5000000);
            }
            I phase=(k*step)%(2*D);
            I x=(phase*A)/(F/U)+100*(dx+(sign>0?tx:0));
            I y=sign*((k*C)/(F/U))+100*(dy+(sign>0?ty:0));
            check(-4*P<=x&&x<5*P);
            x=(x+4*P)%P;
            if(k==N){if(sign<0)bot=y;else top=y;}
            all.push_back({x,y,k<N});
        }
        check(top-bot>2*U);
        // Remaining fixed atoms are farther than one from all inserted atoms.
        I low=all[all.size()-2].y, high=all.back().y;
        int nb=P/U+2*R+3;
        vector<vector<Atom>> bins(nb);
        for(Atom z:all){
            if(z.free)check(z.y>low+2*U&&z.y<high-2*U);
            for(int l=-6;l<=6;l++){
                I x=z.x+l*P;
                if(x>=-R*U&&x<=P+R*U)bins[(x+R*U)/U].push_back({x,z.y,z.free});
            }
        }
        W S=0;
        for(Atom p:all)if(p.free){
            S+=2*3382123479LL;
            int b=(p.x+R*U)/U;
            for(int l=b-R;l<=b+R;l++)
                for(Atom z:bins[l]){
                    I x=z.x-p.x,y=z.y-p.y;
                    if(abs(y)>R*U||abs(x)>R*U)continue;
                    if(x==0&&y==0&&z.free)continue; // uniqueness checked below
                    S+=(z.free?1:2)*potential(x,y);
                }
            int same=0;
            for(Atom z:bins[b])if(z.x==p.x&&z.y==p.y)same++;
            check(same==1);
        }
        check(-W(100000)*B<S&&S<W(100000)*B);
        cout<<m<<" "<<n<<" "<<(I)S<<"\n";
    }
    check(cin.eof());
    cout<<"STRIPS VERIFIED\n";
}
