/* Canonical labels of a signed six-basis Gram graph, via dense nauty.
   Input is a stream of 85 ternary row strings per family (2 represents -1).
   Output lists the original 204 signed vertices in canonical order. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "nauty.h"

enum { DIM = 17, BASES = 6, LINES = BASES*DIM, N = BASES+2*LINES };
static void fail(const char *s) { fprintf(stderr, "%s\n", s); exit(EXIT_FAILURE); }
static void edge(graph *g, int m, int i, int j) { ADDONEEDGE(g,i,j,m); }
static int vertex(int line, int sign) { return BASES+2*line+sign; }

int main(int argc, char **argv) {
    if(argc!=2 || (strcmp(argv[1],"marked") && strcmp(argv[1],"unmarked")))
        fail("usage: canon marked|unmarked");
    int marked=!strcmp(argv[1],"marked");
    int m=SETWORDSNEEDED(N), lab[N], ptn[N], orbits[N];
    graph g[N*SETWORDSNEEDED(N)], canonical[N*SETWORDSNEEDED(N)];
    DEFAULTOPTIONS_GRAPH(opts);
    opts.getcanon=TRUE; opts.defaultptn=FALSE;
    statsblk stats;
    nauty_check(WORDSIZE,m,N,NAUTYVERSIONID);
    char row[32];
    while(scanf("%31s",row)==1) {
        int vectors[LINES][DIM]={{0}};
        for(int i=0;i<DIM;i++) vectors[i][i]=3;
        for(int i=DIM;i<LINES;i++) {
            if(i>DIM && scanf("%31s",row)!=1) fail("incomplete family");
            if(strlen(row)!=DIM) fail("bad row length");
            for(int j=0;j<DIM;j++) {
                if(row[j]<'0' || row[j]>'2') fail("bad entry");
                vectors[i][j]=row[j]=='2'?-1:row[j]-'0';
            }
        }
        EMPTYGRAPH(g,m,N);
        for(int i=0;i<LINES;i++) {
            int group=i/DIM;
            edge(g,m,vertex(i,0),vertex(i,1));
            for(int s=0;s<2;s++) edge(g,m,group,vertex(i,s));
            for(int j=0;j<=i;j++) {
                int d=0;
                for(int k=0;k<DIM;k++) d+=vectors[i][k]*vectors[j][k];
                if(group==j/DIM) {
                    if(d!=(i==j?9:0)) fail("not a weighing basis");
                } else if(d) {
                    if(abs(d)!=3) fail("not unbiased");
                    edge(g,m,vertex(i,0),vertex(j,d<0));
                    edge(g,m,vertex(i,1),vertex(j,d>0));
                }
            }
        }
        for(int j=0;j<N;j++){ lab[j]=j; ptn[j]=1; }
        if(marked) ptn[0]=0;
        ptn[BASES-1]=0; ptn[N-1]=0;
        densenauty(g,lab,ptn,orbits,&opts,&stats,m,N,canonical);
        if(stats.errstatus) fail("canonicalization failed");
        for(int j=BASES;j<N;j++) printf("%d%c",lab[j]-BASES,j==N-1?'\n':' ');
        fflush(stdout);
    }
    return ferror(stdin)?EXIT_FAILURE:EXIT_SUCCESS;
}
