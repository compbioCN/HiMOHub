#include <algorithm>
#include <cmath>
extern "C" void points(int n,int w,int h,int r,const int *x,const int *y,const unsigned char *rgb,unsigned char *out){
 for(int j=0;j<n;++j){
  for(int a=-r;a<=r;++a)for(int b=-r;b<=r;++b){
   if(a*a+b*b>r*r)continue;
   int xx=x[j]+a,yy=y[j]+b;
   if(xx>=0&&yy>=0&&xx<w&&yy<h){
    auto p=out+3*(yy*w+xx);
    p[0]=rgb[3*j];p[1]=rgb[3*j+1];p[2]=rgb[3*j+2];
   }
  }
 }
}
