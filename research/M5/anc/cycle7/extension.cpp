#include <flint/fmpz.h>
#include <flint/fmpq.h>
#include <flint/fmpz_mat.h>
#include <vector>
#include <cstdio>
#include <iostream>
using namespace std;
int main(int argc,char**argv){
 FILE*f=fopen(argc==2?argv[1]:"extension.txt","r"); if(!f)return 1;int n,c;fscanf(f,"%d %d",&n,&c);fmpz_t d,dd,z;fmpz_init(d);fmpz_init(dd);fmpz_init(z);fmpz_fread(f,d);
 fmpz_mat_t G,C,M,R;fmpz_mat_init(G,n,n);fmpz_mat_init(C,n,c);
 for(int i=0;i<n;i++)for(int j=0;j<n;j++)fmpz_fread(f,fmpz_mat_entry(G,i,j));
 for(int i=0;i<n;i++)for(int j=0;j<c;j++)fmpz_fread(f,fmpz_mat_entry(C,i,j));
 fclose(f);
 fmpz_mat_init(R,n,n);int r=fmpz_mat_rref(R,dd,G);vector<int> piv;
 for(int i=0;i<r;i++)for(int j=0;j<n;j++)if(!fmpz_is_zero(fmpz_mat_entry(R,i,j))){piv.push_back(j);break;}
 fmpz_mat_t S,T,X,H;fmpz_mat_init(S,r,r);fmpz_mat_init(T,r,c);fmpz_mat_init(X,r,c);
 for(int i=0;i<r;i++){for(int j=0;j<r;j++)fmpz_set(fmpz_mat_entry(S,i,j),fmpz_mat_entry(G,piv[i],piv[j]));
 for(int j=0;j<c;j++)fmpz_set(fmpz_mat_entry(T,i,j),fmpz_mat_entry(C,piv[i],j));}
 if(!fmpz_mat_solve(X,dd,S,T))return 2;
 if(fmpz_sgn(dd)<0){fmpz_neg(dd,dd);fmpz_mat_neg(X,X);}
 if(argc==2){std::string name=std::string(argv[1])+".alt";FILE*fo=fopen(name.c_str(),"w");
 for(int k=0;k<r;k++){fprintf(fo,"%d",piv[k]);for(int s=0;s<9;s++){fmpz_sub(z,fmpz_mat_entry(X,k,9*s+1),fmpz_mat_entry(X,k,9*s+3));fmpz_mul_2exp(z,z,20);fmpz_fdiv_q(z,z,dd);fprintf(fo," ");fmpz_fprint(fo,z);}fprintf(fo,"\n");}fclose(fo);}
 int failures=0;for(int i=0;i<n;i++)for(int j=0;j<c;j++){
 fmpz_mul(z,dd,fmpz_mat_entry(C,i,j));
 for(int k=0;k<r;k++)fmpz_submul(z,fmpz_mat_entry(G,i,piv[k]),fmpz_mat_entry(X,k,j));
 if(!fmpz_is_zero(z))failures++;}
 cout<<"rank "<<r<<" consistency_failures "<<failures<<endl;
 fmpz_mat_init(H,9,9);for(int a=0;a<9;a++)for(int b=0;b<9;b++){
 auto h=fmpz_mat_entry(H,a,b);if(a==b)fmpz_mul(h,dd,d);
 for(int u=0;u<9;u++)for(int k=0;k<r;k++)fmpz_submul(h,fmpz_mat_entry(T,k,9*u+a),fmpz_mat_entry(X,k,9*u+b));}
 fmpz_mul(z,dd,d);
 cout<<"symmetric complement eigenvalue fraction ";fmpq_t q;fmpq_init(q);fmpq_set_fmpz_frac(q,fmpz_mat_entry(H,0,0),z);fmpq_print(q);cout<<endl;
 fmpz_t al;fmpz_init(al);fmpz_sub(al,fmpz_mat_entry(H,1,1),fmpz_mat_entry(H,1,3));cout<<"alternating complement eigenvalue fraction ";fmpq_set_fmpz_frac(q,al,z);fmpq_print(q);cout<<endl;
 for(int a=0;a<9;a++)for(int b=0;b<9;b++){
 int flip=3*(a%3)+a/3; fmpz_t pred;fmpz_init(pred);if(a==b){fmpz_add(pred,fmpz_mat_entry(H,0,0),al);}
 if(b==flip){fmpz_add(pred,pred,fmpz_mat_entry(H,0,0));fmpz_sub(pred,pred,al);}
 fmpz_mul_ui(fmpz_mat_entry(R,0,0),fmpz_mat_entry(H,a,b),2);if(!fmpz_equal(pred,fmpz_mat_entry(R,0,0)))return 4;fmpz_clear(pred);
 }
 return 0;
}

