// LAPACK's Fortran complex arrays have the same interleaved representation
// guaranteed by C++ for std::complex<double>. No complex values pass by value.
extern "C" {
void dsyev_(const char*,const char*,const int*,double*,const int*,double*,double*,const int*,int*);
void zgeev_(const char*,const char*,const int*,Z*,const int*,Z*,Z*,const int*,Z*,const int*,Z*,const int*,double*,int*);
}
V angular_matrix(int s,int m,Z c,int L){
    int first=std::max(std::abs(s),std::abs(m)),n=L-first+1;
    std::vector<double>d(n+1),off(n);V H(n*n);
    for(int i=0;i<=n;++i){int j=first+i;d[i]=j==0?0.:-double(m*s)/(j*(j+1));
        if(i<n){double k=j+1;off[i]=std::sqrt((k*k-m*m)*(k*k-s*s)/(k*k*(4*k*k-1)));}}
    for(int i=0;i<n;++i){int j=first+i;double lower=i?off[i-1]*off[i-1]:0.;
        H[i+n*i]=double(j*(j+1)-s*(s+1))+double(2*s)*c*d[i]-c*c*(d[i]*d[i]+lower+off[i]*off[i]);
        if(i<n-1)H[i+n*(i+1)]=H[i+1+n*i]=off[i]*(double(2*s)*c-c*c*(d[i]+d[i+1]));
        if(i<n-2)H[i+n*(i+2)]=H[i+2+n*i]=-c*c*off[i]*off[i+1];}
    return H;
}
std::pair<Z,V> angular_pair(int s,int l,int m,Z c,int L){
    int first=std::max(std::abs(s),std::abs(m)),n=L-first+1,k=l-first,info=0,worklen=-1;
    V v(n);v[k]=1;Z val=double(l*(l+1)-s*(s+1));
    if(c.imag()==0){
        V matrix=angular_matrix(s,m,c,L);std::vector<double>H(n*n),values(n);
        for(int j=0;j<n*n;++j)H[j]=matrix[j].real();
        double query=0;const char yes='V',upper='U';
        dsyev_(&yes,&upper,&n,H.data(),&n,values.data(),&query,&worklen,&info);
        require(info==0&&std::isfinite(query),"LAPACK angular workspace query failed");worklen=int(query);std::vector<double>work(worklen);
        dsyev_(&yes,&upper,&n,H.data(),&n,values.data(),work.data(),&worklen,&info);
        require(info==0,"LAPACK real angular eigensolve failed");val=values[k];for(int j=0;j<n;++j)v[j]=H[j+n*k];
    }else{
        int steps=std::max(1,int(std::ceil(4*std::abs(c))));const char no='N',yes='V';int one=1;
        V matrix=angular_matrix(s,m,c,L),values(n),vectors(n*n);Z query,dummy;std::vector<double>rwork(2*n);
        zgeev_(&no,&yes,&n,matrix.data(),&n,values.data(),&dummy,&one,vectors.data(),&n,&query,&worklen,rwork.data(),&info);
        require(info==0&&finite(query),"LAPACK angular workspace query failed");worklen=int(query.real());V work(worklen);
        for(int step=1;step<=steps;++step){matrix=angular_matrix(s,m,c*(double(step)/steps),L);
            zgeev_(&no,&yes,&n,matrix.data(),&n,values.data(),&dummy,&one,vectors.data(),&n,work.data(),&worklen,rwork.data(),&info);
            require(info==0,"LAPACK complex angular eigensolve failed");
            double best=-1;int chosen=0;for(int col=0;col<n;++col){Z inner{};for(int row=0;row<n;++row)inner+=std::conj(vectors[row+n*col])*v[row];if(std::abs(inner)>best){best=std::abs(inner);chosen=col;}}
            for(int j=0;j<n;++j)v[j]=vectors[j+n*chosen];val=values[chosen];
        }
    }
    double norm=0;for(Z z:v)norm+=std::norm(z);norm=std::sqrt(norm);for(Z&z:v)z/=norm;
    return {val,v};
}
Z separation(int s,int l,int m,Z c,double tol){
    require(l>=std::max(std::abs(s),std::abs(m)),"invalid angular indices");
    require(finite(c)&&std::abs(c)<245,"angular c outside supported degree range");
    require(tol>0&&std::isfinite(tol),"invalid angular tolerance");tol=std::max(tol,100*eps);
    int first=std::max(std::abs(s),std::abs(m)),L=std::max(l+12,first+int(std::ceil(2*std::abs(c)))+12);
    Z old(INFINITY,0);
    for(;L<=512;L+=8){auto [A,v]=angular_pair(s,l,m,c,L);double tail=0;
        for(int j=std::max(0,int(v.size())-4);j<int(v.size());++j)tail+=std::norm(v[j]);
        double err=std::abs(A-old)/std::max(1.,std::abs(A));
        if(std::sqrt(tail)<tol&&err<tol)return A+c*c-double(2*m)*c;old=A;
    }throw std::runtime_error("angular spectral truncation did not converge");
}
