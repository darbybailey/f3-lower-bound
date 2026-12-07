/* Exhaustive 3-AP check: for every pair x<w of equal parity in the set, test (x+w)/2 in set.
   Usage: ap3_bruteforce set.txt  (one integer per line, sorted). OpenMP. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); size_t cap=1<<20,n=0; uint64_t*a=malloc(cap*8),x;
  while(fscanf(f,"%lu",&x)==1){ if(n==cap){cap*=2;a=realloc(a,cap*8);} a[n++]=x; }
  uint64_t mx=a[n-1]; uint8_t*bits=calloc(mx/8+1,1);
  for(size_t i=0;i<n;i++) bits[a[i]>>3]|=1<<(a[i]&7);
  long long found=0; unsigned long long checks=0;
  #pragma omp parallel for schedule(dynamic,256) reduction(+:found,checks)
  for(size_t i=0;i<n;i++) for(size_t k=i+1;k<n;k++){ uint64_t s=a[i]+a[k]; if(s&1) continue; checks++;
      uint64_t y=s>>1; if(bits[y>>3]&(1<<(y&7))) found++; }
  printf("n=%zu max=%lu pairs_checked=%llu three_APs_found=%lld\n",n,mx,checks,found);
  return found!=0;
}
