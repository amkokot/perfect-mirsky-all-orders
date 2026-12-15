struct Trial {int r,v,z,turn,sk,y;};
bool pair_trial(int h,double R,double V,double Z,bool full,double y,double sk){
    const double pi=3.14159265359, s=pi/h, s1=pi/R, c=1-s*s/2;
    const bool small=h<20;
    double sc=small?1-s*s/6+pow(s,4)/120:1.;
    const double u=sk*pi*sc/(R*c*c);
    if(u>=.499999999 || (pi*sc/c)*(pi*sc/c)>=(small?10.6:10.3))return false;
    const double k=u*(1+u*s*s/(.5-u));
    if(small){if(k/c>=.40 || (!full && 2*k/c*V>=1.12))return false;}
    else if(!((full && k/c<.27) || (k/c<.24 && 2*k/c*V<.56 && (R<17 || k/c<.20))))return false;
    if(6*V/c>=8.6 || 4.8*V/c>=6.9)return false;
    double b=2*s1/Z;
    if(b>=1 || 2*Z*(1+b*b/12+pow(b,4)/(40*(1-b*b)))>=2.4)return false;
    double theta=small?1.39-s:sk!=1?1.28:h>=32?1.30:h>=25?1.27:1.20;
    if(2*theta+2*s>=2.8 || theta+s>=1.5)return false;
    double bad=4*pow(theta/2-pow(theta/2,3)/6,2)*R;
    if(small){
        double improved=1e5;
        for(int i=0;i<16;i++){
            double l=theta+(pi-theta)*i/16,u=theta+(pi-theta)*(i+1)/16;
            double v=l/2;
            double sn=v*(1-v*v/6+pow(v,4)/120-pow(v,6)/5040);
            improved=min(improved,4*R*sn*sn+pow((1-u*u/24)*(pi-u),2)/(Z-1/(h*V)));
        }
        bad=max(bad,improved);
    }
    bool paid=false;
    for(double a:{.30,.20,.15})if((.94-a)*bad>pi*pi*1.036+(small?10.6:10.3)*sk*sk*(Z-1)/a)paid=true;
    if(!paid || 9*pi*pi*pow(1-theta*theta/24,2)/Z<=60)return false;
    auto extra=[&](double X){double d=X*s1;return (1./12+d*d/(40*(1-d*d)))*X*X*(s*s+(3*s*s+s1*s1+2*s*s1)*(Z-1));};
    double X=min(.79/s1,4/Z);
    if(2*(1+y)*s1>.8)return false;
    double p2=X*(8-X*(Z+extra(X)))/4/pow(1-s*s/6+pow(s,4)/120,2);
    double co=1-2*s*s+2*pow(s,4)/3;
    double ct=2*co+max(0.,2+2*co-p2)/y;
    double lim=full?.955:.90;
    if(k*ct>=lim-1e-8)return false;
    double top=V*(Z+extra(2*(1+y))-1/(1+y));
    if(top<=0 || top>=.4)return false;
    double eta=full?0:.075,D=full?0:1+1/eta;
    for(int j=0;j<ceil(h*(top+1e-9));j++){
        double t=double(j)/h,q=1-t,eps=s*s/(q*q);
        if(4*(1-eps)<3.7)return false;
        double beta=2-t-V-(1+eta)*V*t/q-eps;
        if(beta<=0 || 40<=D/pow(q,3))return false;
        double d=t*beta/(q*q+eps*t);
        if(d>=y)continue;
        double H=V*(1+(1+eta)*t/q),ca=D/q/(40-D/pow(q,3)),ce=max(ca,1/2.7);
        double area=(p2-2-y)/2,m0=(1-H*t-ce*(y-d)+q*(area-(y-d)/1.4))/2;
        if(m0<=0 || area<=(y-d)/1.4)return false;
        double sinc=1-s*s/6,cm=pow(1+1/q,2)/(4*sinc*sinc*m0);
        if(cm>=3)return false;
        for(double r:{d,y}){
            if(r==0)continue;
            ct=max(ct,((H+t/pow(q*sinc,2))*t+max({pow(1+pi*t/2,2),3.2,ca})*(r-d)+3*cm/(3-cm)*pow(H*t+ce*(r-d),2))/r);
        }
        if(k*ct>=lim-1e-8)return false;
    }
    return true;
}
bool angle_trial(int h,double R,double Z,bool full,double sk,double nu){
    if(h<28 || R<11 || sk>=1)return false;
    double pi=3.14159265359,s=pi/h,B=1.40*R/(pi*pi),A=1-s*s/2-pi/R,P=pi/(2*R);
    if(B<=1 || B>60/(pi*pi))return false;
    double T=(sqrt(Z/B)+sk/B)/(1-1/B);
    if(!full)while(T*(14.5/(pi*pi)-1)<sk+Z/(4*T))T+=.01;
    return A*T>P && 1-2*nu+(Z-1)*T*T/(A*T-P)<sk*(1-s*s/6)-1e-8;
}
bool propose(int h,I rad,I vv,I zz,bool full,I nu,bool bal,bool weak=false){
    if(h<12 || rad<9*F || vv>1330*m || zz>1165*m)return false;
    int r=min(I(390),rad/(100*m)),v=divq(vv,5*m,true)*5,z=divq(zz,2*m,true)*2;
    int turn=bal?nu/(2*m)*2:0;
    using Key=array<int,6>;
    static map<Key,bool> cache;
    Key key={h,r,v,z,int(full),turn};
    if(z>1165)return false;
    auto it=cache.find(key);if(it!=cache.end())return it->second;
    bool passed=false;
    for(int sk=bal?740:1000;sk<=(bal?990:1000);sk+=10){
        if(bal && !angle_trial(h,r*.1,z*.001,full,sk*.001,turn*.001))continue;
        for(int y=30;y<=165;y+=2)if(pair_trial(h,r*.1,v*.001,z*.001,full,y*.001,sk*.001)){
            cout<<"ROW "<<h<<" "<<r<<" "<<v<<" "<<z<<" "<<full<<" "<<turn<<" "<<sk<<" "<<y<<'\n';
            passed=true;break;
        }
        if(passed)break;
    }
    return cache[key]=passed;
}
