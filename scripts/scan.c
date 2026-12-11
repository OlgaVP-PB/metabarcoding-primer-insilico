// scan.c: report primer binding sites with <= MAXMM mismatches on both strands of every FASTA record
// usage: scan genome.fa MAXMM name1 PATTERN1 3end1(R|L) name2 PATTERN2 ...   (patterns given as they bind the + strand)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static unsigned char code(char c){switch(c){case 'A':case 'a':return 1;case 'C':case 'c':return 2;case 'G':case 'g':return 4;case 'T':case 't':return 8;
 case 'R':return 5;case 'Y':return 10;case 'S':return 6;case 'W':return 9;case 'K':return 12;case 'M':return 3;case 'B':return 14;case 'D':return 13;case 'H':return 11;case 'V':return 7;case 'N':return 15;default:return 0;}}
static unsigned char comp(unsigned char m){return ((m&1)<<3)|((m&2)<<1)|((m&4)>>1)|((m&8)>>3);}
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); int MAXMM=atoi(argv[2]); int np=(argc-3)/3;
  char**nm=malloc(np*sizeof(char*)); unsigned char**pm=malloc(np*sizeof(char*)); int*pl=malloc(np*sizeof(int)); char*end3=malloc(np);
  for(int k=0;k<np;k++){nm[k]=argv[3+3*k]; char*p=argv[4+3*k]; pl[k]=strlen(p); pm[k]=malloc(pl[k]); for(int i=0;i<pl[k];i++)pm[k][i]=code(p[i]); end3[k]=argv[5+3*k][0];}
  size_t cap=1<<24,n=0; unsigned char*s=malloc(cap); char name[512]="",line[1<<16];
  #define FLUSH if(n){ for(int strand=0;strand<2;strand++){ unsigned char*t=s; if(strand){t=malloc(n); for(size_t i=0;i<n;i++)t[i]=comp(s[n-1-i]);} \
    for(int k=0;k<np;k++){int L=pl[k]; for(size_t i=0;i+L<=n;i++){int mm=0,m3=0; for(int j=0;j<L;j++){ if(!(t[i+j]&pm[k][j])){mm++; if((end3[k]=='R'&&j>=L-4)||(end3[k]=='L'&&j<4))m3++; if(mm>MAXMM)break;}} \
      if(mm<=MAXMM) printf("%s\t%c\t%s\t%zu\t%d\t%d\t%zu\n",name,strand?'-':'+',nm[k],i,mm,m3,n);}} if(strand)free(t);} n=0; }
  while(fgets(line,sizeof line,f)){
    if(line[0]=='>'){FLUSH; sscanf(line+1,"%511s",name); continue;}
    for(char*c=line;*c;c++){ if(*c=='\n'||*c=='\r')continue; if(n==cap){cap*=2;s=realloc(s,cap);} s[n++]=code(*c);}
  }
  FLUSH; return 0;}
