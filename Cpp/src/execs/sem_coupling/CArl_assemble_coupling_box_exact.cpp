// Direct coupling of axis-aligned affine hexahedra. No interpolation on a P1
// intersection mesh. Numbering is explicitly provided by the owning solver.
// Output: real64, int32 PETSc binary AIJ format (as in this CArl archive).
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <sstream>
#include <string>
#include <vector>
#include <sys/stat.h>

namespace {
using V = std::array<double,3>;
using Id = std::array<int,3>;
struct Box { V lo,hi; };
struct Element { Box b; int p; std::vector<Id> id; };
struct Mesh { int nd; std::vector<Element> e; };
void require(bool yes,const std::string& why) { if(!yes) throw std::runtime_error(why); }
// On [-1,1]. Return P_n and P'_n, avoiding the endpoint formula.
std::pair<double,double> legendre(int n,double x) {
    double a=1,b=x,da=0,db=1;
    if(n==0) return {a,da};
    for(int k=2;k<=n;++k) {
        double c=((2*k-1)*x*b-(k-1)*a)/k;
        double dc=((2*k-1)*(b+x*db)-(k-1)*da)/k;
        a=b;b=c;da=db;db=dc;
    }
    return {b,db};
}
std::vector<double> gll(int p) {
    std::vector<double> x(p+1); x.front()=-1;x.back()=1;
    const double pi=std::acos(-1.);
    for(int i=1;i<p;++i) {
        double t=-std::cos(pi*i/p); bool ok=false;
        for(int iter=0;iter<60;++iter) {
            auto P=legendre(p,t);
            double dd=(2*t*P.second-p*(p+1)*P.first)/(1-t*t);
            double d=P.second/dd;t-=d;
            if(std::abs(d)<2e-15) {ok=true;break;}
        }
        require(ok && t>-1 && t<1,"GLL root iteration failed"); x[i]=t;
    }
    return x;
}
std::vector<std::pair<double,double>> gauss(int n) {
    std::vector<std::pair<double,double>> a(n);
    for(int i=0;i<n;++i) {
        double t=-std::cos(std::acos(-1.)*(i+.75)/(n+.5)); bool ok=false;
        for(int k=0;k<60;++k) {
            auto P=legendre(n,t); double d=P.first/P.second; t-=d;
            if(std::abs(d)<2e-15) {ok=true;break;}
        }
        require(ok,"Gauss root iteration failed");
        double d=legendre(n,t).second;
        a[i]={t,2/((1-t*t)*d*d)};
    }
    return a;
}
// Product form also evaluates derivatives at interpolation nodes without 0/0.
void lagrange(const std::vector<double>& x,double t,std::vector<double>& v,std::vector<double>& d) {
    int n=x.size();v.assign(n,0);d.assign(n,0);
    for(int i=0;i<n;++i) {
        double den=1,num=1;
        for(int j=0;j<n;++j) if(j!=i) {den*=x[i]-x[j];num*=t-x[j];}
        v[i]=num/den;
        for(int k=0;k<n;++k) if(k!=i) {
            double s=1;
            for(int j=0;j<n;++j) if(j!=i && j!=k) s*=t-x[j];
            d[i]+=s/den;
        }
    }
}
struct Basis { double v; V d; };
std::vector<Basis> basis(const Element& e,const V& pt) {
    auto x=gll(e.p);std::vector<double> v[3],d[3];
    for(int a=0;a<3;++a) {
        double h=e.b.hi[a]-e.b.lo[a];
        lagrange(x,2*(pt[a]-e.b.lo[a])/h-1,v[a],d[a]);
        for(auto& y:d[a]) y*=2/h;
    }
    std::vector<Basis> out;
    for(int k=0;k<=e.p;++k) for(int j=0;j<=e.p;++j) for(int i=0;i<=e.p;++i)
        out.push_back({v[0][i]*v[1][j]*v[2][k],{{d[0][i]*v[1][j]*v[2][k],v[0][i]*d[1][j]*v[2][k],v[0][i]*v[1][j]*d[2][k]}}});
    return out;
}
Box intersect(const Box& a,const Box& b) {
    Box r;for(int i=0;i<3;++i) {r.lo[i]=std::max(a.lo[i],b.lo[i]);r.hi[i]=std::min(a.hi[i],b.hi[i]);}return r;
}
double volume(const Box& b) {
    double v=1;for(int a=0;a<3;++a) {double h=b.hi[a]-b.lo[a];if(h<=0) return 0;v*=h;}return v;
}
Mesh read_mesh(const std::string& path) {
    std::ifstream f(path);std::string magic;Mesh m;int ne;
    require(bool(f>>magic>>m.nd>>ne) && magic=="CARL_BOX_MAP_V1" && m.nd>0 && ne>0 && m.nd<=3000000 && ne<=10000,"Invalid map header: "+path);
    std::vector<V> pos(m.nd);std::vector<int> comp(m.nd,-1);std::map<std::array<long long,4>,int> geometric_ids;
    for(int e=0;e<ne;++e) {
        Element el;require(bool(f>>el.p) && el.p>=1 && el.p<=8,"Unsupported order in "+path);
        for(int a=0;a<3;++a) require(bool(f>>el.b.lo[a]>>el.b.hi[a]) && std::isfinite(el.b.lo[a]) && std::isfinite(el.b.hi[a]) && el.b.hi[a]-el.b.lo[a]>1e-9 && std::abs(el.b.lo[a])<1e6 && std::abs(el.b.hi[a])<1e6,"Invalid box in "+path);
        auto g=gll(el.p);
        for(int k=0;k<=el.p;++k) for(int j=0;j<=el.p;++j) for(int i=0;i<=el.p;++i) {
            Id ids;require(bool(f>>ids[0]>>ids[1]>>ids[2]),"Truncated map "+path);
            int ijk[3]={i,j,k};V x;
            for(int a=0;a<3;++a) x[a]=el.b.lo[a]+.5*(g[ijk[a]]+1)*(el.b.hi[a]-el.b.lo[a]);
            for(int c=0;c<3;++c) {
                int n=ids[c];require(n>=0 && n<m.nd,"DOF out of range: "+path);
                if(comp[n]>=0) {
                    require(comp[n]==c,"DOF component collision: "+path);
                    for(int a=0;a<3;++a) require(std::abs(pos[n][a]-x[a])<1e-9,"Inconsistent shared DOF position: "+path);
                } else {pos[n]=x;comp[n]=c;}
                // Detect disconnected coincident points in the benchmark maps (1 nm grid).
                std::array<long long,4> key={{std::llround(x[0]*1e9),std::llround(x[1]*1e9),std::llround(x[2]*1e9),c}};
                auto q=geometric_ids.emplace(key,n);require(q.second || q.first->second==n,"Coincident DOFs not identified: "+path);
            }
            el.id.push_back(ids);
        }
        for(const auto& old:m.e) require(volume(intersect(old.b,el.b))<=1e-10*std::min(volume(old.b),volume(el.b)),"Overlapping elements in "+path);
        m.e.push_back(std::move(el));
    }
    require(!(f>>magic),"Unexpected map data: "+path);
    require(std::find(comp.begin(),comp.end(),-1)==comp.end(),"Unused DOF in "+path);
    return m;
}
struct Matrix {
    int nr,nc;std::vector<std::map<int,double>> rows;
    Matrix(int r,int c):nr(r),nc(c),rows(r){}
    void add(int i,int j,double v) {rows[i][j]+=v;}
};
void accumulate(Matrix& C,const Element& m,const Element& s,const std::vector<Basis>& bm,const std::vector<Basis>& bs,double w,double l2,double h1) {
    // Identical to historical weak_formulations.cpp: L2 + 2*kappa*epsilon:epsilon.
    for(unsigned i=0;i<bm.size();++i) for(unsigned j=0;j<bs.size();++j) {
        double dot=0;for(int a=0;a<3;++a) dot+=bm[i].d[a]*bs[j].d[a];
        for(int c=0;c<3;++c) for(int d=0;d<3;++d) {
            double val=h1*bm[i].d[d]*bs[j].d[c];
            if(c==d) val+=l2*bm[i].v*bs[j].v+h1*dot;
            C.add(m.id[i][c],s.id[j][d],w*val);
        }
    }
}
void put32(std::ostream& f,std::uint32_t n) {for(int i=3;i>=0;--i) f.put(static_cast<char>((n>>(8*i))&255));}
void put64(std::ostream& f,double x) {
    static_assert(sizeof(double)==8 && std::numeric_limits<double>::is_iec559,"IEEE double required");
    std::uint64_t b;std::memcpy(&b,&x,8);for(int i=7;i>=0;--i) f.put(static_cast<char>((b>>(8*i))&255));
}
void save(const Matrix& a,const std::string& path) {
    std::uint64_t count=0;
    for(const auto& row:a.rows) for(auto v:row) {require(std::isfinite(v.second),"Nonfinite matrix"); if(v.second!=0.) ++count;}
    require(count<=2147483647,"PETSc int32 nnz overflow");
    std::ofstream f(path,std::ios::binary);require(bool(f),"Cannot open "+path);
    put32(f,1211216);put32(f,a.nr);put32(f,a.nc);put32(f,count);
    for(const auto& row:a.rows) {unsigned n=0;for(auto v:row) if(v.second!=0.) ++n;put32(f,n);}
    for(const auto& row:a.rows) for(auto v:row) if(v.second!=0.) put32(f,v.first);
    for(const auto& row:a.rows) for(auto v:row) if(v.second!=0.) put64(f,v.second);
    f.close();require(bool(f),"Write failed: "+path);
    std::ofstream info(path+".info");info<<"-matload_block_size 1\n";info.close();require(bool(info),"Write failed: "+path+".info");
    std::cout<<path<<": "<<a.nr<<" x "<<a.nc<<", nnz="<<count<<'\n';
}
std::map<std::string,std::string> params(const char* file) {
    std::ifstream f(file);require(bool(f),"Cannot open parameter file");
    std::map<std::string,std::string> p;std::string line;
    while(std::getline(f,line)) {
        line=line.substr(0,line.find('#'));std::istringstream in(line);std::string k,v,x;
        if(!(in>>k)) continue;
        require(bool(in>>v) && !(in>>x) && p.emplace(k,v).second,"Bad or duplicate key: "+k);
    }
    require(p.size()==6,"Expected six keys: MapA MapB MediatorMap CouplingWidth CouplingRigidity OutputFolder");return p;
}
}
int main(int argc,char** argv) {
    try {
        require(argc==3 && std::string(argv[1])=="-i","Usage: CArl_assemble_coupling_box_exact -i parameters.txt");
        auto p=params(argv[2]);
        auto A=read_mesh(p.at("MapA")),B=read_mesh(p.at("MapB")),M=read_mesh(p.at("MediatorMap"));
        auto num=[&](const std::string& key) {std::size_t n=0;double x=std::stod(p.at(key),&n);require(n==p.at(key).size()&&std::isfinite(x)&&x>0,"Bad "+key);return x;};
        double h=num("CouplingWidth"),k=num("CouplingRigidity"),l2=k/(h*h);
        require(std::isfinite(l2),"Invalid L2 scaling");
        Matrix CA(M.nd,A.nd),CB(M.nd,B.nd),CM(M.nd,M.nd);
        unsigned long cells=0;double total=0;
        for(const auto& m:M.e) {
            double covered=0;
            for(const auto& a:A.e) {
                Box ma=intersect(m.b,a.b);if(volume(ma)==0) continue;
                for(const auto& b:B.e) {
                    Box c=intersect(ma,b.b);double vol=volume(c);
                    if(vol<=1e-12*volume(m.b)) continue;
                    covered+=vol;++cells;
                    // Each coordinate degree <= max(p_M+p_A,p_M+p_B,2*p_M).
                    // H1 differentiations only reduce degree. Affine map: constant Jacobian.
                    int degree=m.p+std::max(m.p,std::max(a.p,b.p));
                    auto q=gauss((degree+2)/2);
                    for(auto x:q) for(auto y:q) for(auto z:q) {
                        V pt;double r[3]={x.first,y.first,z.first};
                        for(int d=0;d<3;++d) pt[d]=c.lo[d]+.5*(r[d]+1)*(c.hi[d]-c.lo[d]);
                        double w=vol/8*x.second*y.second*z.second;
                        auto bm=basis(m,pt),ba=basis(a,pt),bb=basis(b,pt);
                        accumulate(CA,m,a,bm,ba,w,l2,k);accumulate(CB,m,b,bm,bb,w,l2,k);accumulate(CM,m,m,bm,bm,w,l2,k);
                    }
                }
            }
            require(std::abs(covered-volume(m.b))<=1e-8*volume(m.b),"Mediator not fully covered by A and B");total+=covered;
        }
        const std::string out=p.at("OutputFolder");struct stat st;
        require(stat(out.c_str(),&st)==0 && S_ISDIR(st.st_mode),"Create OutputFolder before assembly");
        std::cout<<std::setprecision(17)<<"Intersection boxes: "<<cells<<", covered volume: "<<total<<'\n';
        save(CA,out+"/coupling_matrix_macro.petscmat");save(CB,out+"/coupling_matrix_micro.petscmat");save(CM,out+"/coupling_matrix_mediator.petscmat");
        return 0;
    } catch(const std::exception& e) {std::cerr<<"Coupling error: "<<e.what()<<'\n';return 1;}
}
