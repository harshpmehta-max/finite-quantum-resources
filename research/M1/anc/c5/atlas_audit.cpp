// Independent augmentation by sorted row degrees and canonicalization under both column
// permutations and equal-degree row permutations. Distinguished first full row.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <set>
#include <vector>
using namespace std;using Key=uint64_t;using Row=array<int,7>;
int bc(int v){return __builtin_popcount((unsigned)v);}
Key canon(const Row& a,int n){
 array<int,6> ix;for(int i=0;i<n;++i)ix[i]=i+1;Key best=~Key(0);
 vector<pair<int,int>> gs;
 for(int i=0;i<n;){int j=i+1;while(j<n&&bc(a[i+1])==bc(a[j+1]))++j;gs.push_back({i,j});i=j;}
 do{
  int code[7]{};for(int k=0;k<n;++k)for(int j=0;j<7;++j)code[j]=2*code[j]+((a[ix[k]]>>j)&1);
  sort(code,code+7,greater<int>());Key val=0;
  for(int k=0;k<n;++k){int mask=0;for(int j=0;j<7;++j)mask|=((code[j]>>(n-1-k))&1)<<j;val=(val<<7)|mask;}
  best=min(best,val);bool changed=false;
  for(auto it=gs.rbegin();it!=gs.rend();++it)if(next_permutation(ix.begin()+it->first,ix.begin()+it->second)){changed=true;break;}
  if(!changed)break;
 }while(true);
 return best;
}
Row decode(Key k,int n){
 Row a{};a[0]=127;for(int i=n;i>=1;--i){a[i]=k&127;k>>=7;}return a;
}
bool ok(const Row& a){
 int d[7]{};for(int i=0;i<7;++i)for(int j=0;j<7;++j)if(a[i]>>j&1)d[j]|=1<<i;
 bool triple=false;
 for(int i=0;i<7;++i){if(bc(d[i])<3)return false;triple|=bc(d[i])==3||bc(a[i])==3;
  for(int j=0;j<i;++j)if(bc(d[i])==3&&bc(d[j])==3&&bc(d[i]&d[j])>=2)return false;}
 return triple;
}
int main(int argc,char**argv){
 if(argc!=2)return 2;set<Key>old={0};
 for(int n=1;n<=6;++n){set<Key>fresh;
  for(Key key:old){Row a=decode(key,n-1);int sum=0;for(int i=1;i<n;++i)sum+=bc(a[i]);
   for(int v=1;v<128;++v){int k=bc(v);if(k<3||(n>1&&k<bc(a[n-1]))||sum+(7-n)*k>24||sum+k+(6-n)*7<24)continue;
    bool rep=false;for(int i=1;i<n;++i)if(k==3&&bc(a[i])==3&&bc(a[i]&v)>=2)rep=true;if(rep)continue;
    a[n]=v;if(n==6&&!ok(a))continue;fresh.insert(canon(a,n));}}
  old.swap(fresh);cout<<n<<" "<<old.size()<<endl;
 }
 ifstream f(argv[1]);set<Key>keys;Row a;
 while(f>>a[0]){for(int i=1;i<=6;++i)f>>a[i];keys.insert(canon(a,6));}
 if(old!=keys){cerr<<"coverage mismatch "<<old.size()<<" "<<keys.size()<<endl;return 1;}
 cout<<"All independently generated cases match the atlas"<<endl;
}
