            I pinned=F;
            if(!goal && h==ref && low>0){
                auto mid=hist;
                for(int rep=0;rep<12;rep++){
                    auto old=mid;
                    I cgoal=run(run,h,low,mid);
                    if(cgoal>=0 && cgoal<=low){res.last=n;return 0;}
                    if(cgoal>=0)pinned=min(pinned,cgoal);
                    if(old==mid)break;
                }
                for(int i=0;i<h;i++)hist[i]=max(hist[i],mid[i]);
            }
