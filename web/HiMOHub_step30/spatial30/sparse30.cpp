// Input matrix CSC, graph symmetric binary CSR (no self edges)
#include <vector>
#include <cmath>
#include <cstdint>
extern "C" void analyze(int n,int g,const int* col,const int* row,const int64_t* ptr,const int* adj,const int* ind,const double* dep,double* ans,int npair,const int* combos,double* results){
    std::vector<double> b(n,0),a(n,0);
    const double S=adj[n];
    for (int j=0;j<g;j++){
        auto p=ptr[j],q=ptr[j+1];
        if(q-p<5)continue;
        double sum=0,ss=0,s3=0,s4=0,weighted=0,na=0;
        for(auto t=p;t<q;t++){
            int i=row[t];
            double x=b[i]=std::log1p((col[t]*1.e4)/dep[i]);
            sum+=x;ss+=x*x;s3+=x*x*x;s4+=x*x*x*x;
            weighted+=x*(adj[i+1]-adj[i]);
        }
        for(auto t=p;t<q;t++){
            int i=row[t];double val=b[i];double near=0;
            for(int v=adj[i];v<adj[i+1];v++)near+=b[ind[v]];
            na+=val*near;
        }
        for(auto t=p;t<q;t++)b[row[t]]=0;
        double mu=sum/n,cv=ss-mu*sum;
        if(cv<1.e-10)continue;
        ans[2*j]=n/S*(na-2*weighted*mu+S*mu*mu)/cv;
        ans[2*j+1]=n*(s4-4*s3*mu+6*mu*mu*ss-3*mu*mu*mu*sum)/(cv*cv);
    }
    // LIANA pairs. First subunit is sparse pivot chosen by prevalence.
    for(int p=0;p<npair;p++){
        const int *rs=combos+p*20; int li=rs[0],ri=rs[10];
        auto lp=ptr[li],lq=ptr[li+1],rp=ptr[ri],rq=ptr[ri+1];
        double wL=0,wR=0,w=0,link=0;
        for(int side=0;side<2;side++){
            const int* k=rs+10*side;
            int cnt=1;while(cnt<10&&k[cnt]>=0)cnt++;
            std::vector<double>&temp=side?b:a;
            auto start=ptr[*k],end=ptr[*k+1];
            for(auto t=start;t<end;t++){
                int i=row[t];temp[i]=std::log1p((col[t]*1.e4)/dep[i]);
            }
            for(int c=1;c<cnt;c++){
                int z=k[c];auto v=ptr[z],limit=ptr[z+1];
                for(auto t=start;t<end;t++){
                    int i=row[t];while(v<limit&&row[v]<i) v++;
                    if(v==limit||row[v]!=i)temp[i]=0;
                    else temp[i]*=std::log1p((col[v]*1.e4)/dep[i]);
                }
            }
            double margin=0;int count=0;
            for(auto t=start;t<end;t++){
                int i=row[t];
                if(cnt>1&&temp[i]>0)temp[i]=std::pow(temp[i],1./cnt);
                margin+=temp[i]*(adj[i+1]-adj[i]);
                count+=temp[i]>0;
            }
            results[p*6+side]=count;
            if(side)wR=margin;else wL=margin;
        }
        for(auto t=lp;t<lq;t++){
            int i=row[t]; if(!a[i])continue;
            double ng=0;
            for(int v=adj[i];v<adj[i+1];v++){double m=b[ind[v]];ng+=m;link+=m>0;}
            w+=a[i]*ng;
        }
        results[p*6+2]=link;results[p*6+3]=w/S;results[p*6+4]=(wL*wR>0?w*S/(wL*wR):0);results[p*6+5]=wL*wR/(S*S);
        for(auto t=rp;t<rq;t++)b[row[t]]=0;
        for(auto t=lp;t<lq;t++)a[row[t]]=0;
    }
}
