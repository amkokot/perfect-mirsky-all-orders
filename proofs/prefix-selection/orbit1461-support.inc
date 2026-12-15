    // Lower bound every support direction using an orbit of a unit vertex.
    if(n<=24 && den>=16){
      constexpr int dirs=96;
      array<I,dirs> support{};
      I pw=F, step=left+right, circ=2*unit;
      for(int q=0;q<=3*n;q++){
        if(pw<=H)break;
        I mid=(q*step)%circ;
        for(int j=0;j<dirs;j++){
          I delta=abs(mid*dirs-I(j)*circ);delta=min(delta,circ*dirs-delta);
          I y=divq(W(PU)*(2*delta+circ+I(q)*dirs*(jj-ii)*2),circ*dirs,true);
          if(y>=1500*m)continue;
          I y2=sq(y),yl=lo(y,y);
          I co=F-divq(y2,2,true)+lo(yl,yl)/24-divq(up(sq(y2),y2),720,true);
          support[j]=max(support[j],lo(pw,co));
        }
        pw=lo(pw,F-E);
      }
      H=max(H,*min_element(support.begin(),support.end()));
    }
