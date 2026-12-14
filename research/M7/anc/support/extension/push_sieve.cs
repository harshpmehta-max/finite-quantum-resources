using System;using System.IO;using System.Linq;using System.Collections.Generic;
public class Sieve{
 const int p=401;static int[] f=new int[41],inv=new int[p],tar=new int[6561],cnt=new int[6561];static int[,]V=new int[41,5],freq=new int[41,41];static int[] ids=new int[12],uk=new int[12],b=new int[5];static int[,]M=new int[6,6];static int mod(int t){t%=p;return t<0?t+p:t;}static int pow(int t,int a){int z=1;if(a<0){t=inv[t];a=-a;}for(int j=0;j<a;j++)z=z*t%p;return z;}
 static void init(){for(int i=1;i<p;i++)for(int j=1;j<p;j++)if(i*j%p==1){inv[i]=j;break;}
 int x=101,ii=20,rt=53,xx=x*x%p;int c=mod(2*x*inv[mod(1+xx)]);int ss=mod((1-xx)*inv[mod(1+xx)]);int m=mod(x+ii*mod((xx+1)*inv[rt])); // sqrt(1-x^2)=(sqrt5-1)/sqrt2=(x^2+1)/sqrt2
 int h=mod(c+ii*ss),a=m*inv[h]%p,b0=m*h%p;int[] z={inv[a],a,b0,inv[b0]};int[] es={1,9,81,729};int skew=mod(ii*mod((1+xx)*inv[mod(4*x*(1-xx))]));
 for(int j=0;j<4;j++){tar[3280+es[j]]=tar[3280-es[j]]=p-1;int t=es[(j+1)%4]-es[j];tar[3280+t]=skew;tar[3280-t]=p-skew;}
 int n=0;for(int i=-2;i<=2;i++)for(int j=-2;j<=2;j++)for(int k=-2;k<=2;k++)for(int l=-2;l<=2;l++)if(Math.Abs(i)+Math.Abs(j)+Math.Abs(k)+Math.Abs(l)<=2){
 int[] v={i,j,k,l};f[n]=i+9*j+81*k+729*l;V[n,0]=1;
 for(int g=0;g<4;g++){int t=1;for(int r=0;r<4;r++)t=t*pow(z[(r+g)%4],v[r])%p;V[n,g+1]=t;}n++;}
 for(int i=0;i<41;i++)for(int j=0;j<41;j++)freq[i,j]=3280+f[j]-f[i];
 }
 static bool full(int cols){if(cols>5)return false;
 for(int i=0;i<cols;i++){int q=i;while(q<5&&M[q,i]==0)q++;if(q==5)return false;
 if(q!=i)for(int j=i;j<cols;j++){int v=M[i,j];M[i,j]=M[q,j];M[q,j]=v;}
 for(int t=i+1;t<5;t++){int h=M[t,i]*inv[M[i,i]]%p;for(int j=i+1;j<cols;j++)M[t,j]=mod(M[t,j]-h*M[i,j]);}}
 return true;}
 static bool kill(int k){for(int i=0;i<k;i++)for(int j=0;j<k;j++)cnt[freq[ids[i],ids[j]]]++;
 bool ret=false;for(int i=0;i<k&&!ret;i++){int n=0;Array.Clear(b,0,5);bool uniq=false;
 for(int j=0;j<k;j++){int d=freq[ids[i],ids[j]];if(cnt[d]>1){uk[n++]=ids[j];continue;}if(tar[d]==0)continue;uniq=true;for(int g=0;g<5;g++)b[g]=mod(b[g]+tar[d]*V[ids[j],g]);}
 int nc=n+(uniq?1:0);if(nc>5)continue;for(int g=0;g<5;g++){for(int t=0;t<n;t++)M[g,t]=V[uk[t],g];M[g,n]=b[g];}
 ret=full(nc);}
 for(int i=0;i<k;i++)for(int j=0;j<k;j++)cnt[freq[ids[i],ids[j]]]--;return ret;}
 public static void Main(string[] args){init();foreach(string name in args){int n=0,h=0;using(var sw=new StreamWriter(name+".left"))foreach(string line in File.ReadLines(name)){var vs=line.Split(',');int k=vs.Length;for(int i=0;i<k;i++)ids[i]=int.Parse(vs[i]);n++;if(!kill(k)){h++;sw.WriteLine(line);}}Console.WriteLine(name+" total "+n+" remain "+h);}}
}
