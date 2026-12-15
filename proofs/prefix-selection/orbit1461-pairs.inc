    // A nonprofitable adjacent inversion needs two rotated displacements
    // whose signed sum has modulus at least twice the good cutoff.
    I cprice=8*n*lo(H2,lo(sinlow(cutoff/2),sinlow(cutoff/2)));
    if(cprice>=budget)return true;
    I maxangle=PU;
    for(I upper=550*m;upper<=2*F;upper+=25*m){
        I sn=sinlow(upper/2);
        if(4*n*lo(H2,lo(sn,sn))>=budget){maxangle=upper;break;}
    }
    const int pairs=24;
    bool paid=4*n*H2>=budget;
    I zu2=zu-H2/n;
    for(int j=0;j<pairs && paid;j++){
        I sl=2*cutoff+(PL-2*cutoff)*j/pairs;
        I su=2*cutoff+divq((PU-2*cutoff)*(j+1),pairs,true);
        I sn=sinlow(sl/4);
        // All other principal mismatches obey |u| <= pi.
        I rest=lo(max(divq(W(2)*F*F,PU),F-divq(sq(maxangle),24,true)),pospart(PL-su));
        I price=8*n*lo(H2,lo(sn,sn))+divq(W(lo(rest,rest))*F,zu2);
        paid=price>=budget;
    }
    if(paid)return true;
