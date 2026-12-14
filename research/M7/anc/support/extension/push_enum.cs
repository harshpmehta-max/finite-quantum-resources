using System;
using System.IO;
using System.Collections.Generic;
public class Shapes{
 static int[][] ex=new int[41][]; static int[] f=new int[41],ids=new int[12];static int[,] bit=new int[41,41];static int[,] perm=new int[16,41];static int[,] permDiff=new int[16,41];static int k, max, hit;static HashSet<string> seen=new HashSet<string>(); static StreamWriter sw;
 static int pack(int[] v){return v[0]+9*v[1]+81*v[2]+729*v[3];}
 static void save(){
 // Canonicalize the literal subset under the 16 signed symmetries first, then under every translation and symmetry.
 ulong mask=0;for(int j=0;j<k;j++)mask|=1UL<<ids[j];
 for(int g=1;g<16;g++){if(max==1023 && g%8!=0 && g%8!=7)continue;ulong m=0;for(int j=0;j<k;j++)m|=1UL<<perm[g,ids[j]];if(m<mask)return;}
 var a=new int[k];int[] best=null;
 for(int g=0;g<16;g++){if(max==1023 && g%8!=0 && g%8!=7)continue;for(int j=0;j<k;j++)a[j]=permDiff[g,ids[j]];Array.Sort(a);int h=a[0];for(int j=0;j<k;j++)a[j]-=h;
 bool less=best==null;if(best!=null){for(int j=1;j<k;j++)if(a[j]!=best[j]){less=a[j]<best[j];break;}}
 if(less)best=(int[])a.Clone();}
 string s=string.Join(",",best);if(seen.Add(s))sw.WriteLine(string.Join(",",new ArraySegment<int>(ids,0,k)));
 }
 static void rec(int n,int start,int fl){if(n==k){if((fl&max)==max){hit++;save();}return;}
 for(int j=start;j<=41-k+n;j++){int v=0;for(int i=0;i<n;i++)v|=bit[ids[i],j];ids[n]=j;rec(n+1,j+1,fl|v);}}
 public static void Main(string[] args){k=int.Parse(args[0]); max=args[1]=="cyc"?255:1023;int n=0;
 for(int a=-2;a<=2;a++)for(int b=-2;b<=2;b++)for(int c=-2;c<=2;c++)for(int d=-2;d<=2;d++)if(Math.Abs(a)+Math.Abs(b)+Math.Abs(c)+Math.Abs(d)<=2){ex[n]=new int[]{a,b,c,d};f[n]=pack(ex[n]);n++;}
 var lut=new Dictionary<int,int>();for(int i=0;i<41;i++)lut[f[i]]=i;
 int[] e={1,9,81,729};int[] fr={1,9,81,729,8,72,648,728,80,720};
 for(int i=0;i<41;i++)for(int j=0;j<41;j++){int x=Array.IndexOf(fr,Math.Abs(f[i]-f[j]));if(x>=0)bit[i,j]=1<<x;}
 for(int g=0;g<16;g++)for(int i=0;i<41;i++){int[] v=new int[4];for(int j=0;j<4;j++)v[(g%4+(g%8>=4?-j:j)+4)%4]=(g>=8?-1:1)*ex[i][j];permDiff[g,i]=pack(v);perm[g,i]=lut[pack(v)];}
 using(sw=new StreamWriter(args[2]))rec(0,0,0);Console.WriteLine(k+" "+max+" literal "+hit+" shapes "+seen.Count);
 }}

