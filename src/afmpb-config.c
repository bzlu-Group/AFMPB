#define _XOPEN_SOURCE 700
#include "afmpb-config.h"
#include <ctype.h>
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdarg.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>
#include <sys/stat.h>
#include <unistd.h>

static int fail(const char *where, const char *fmt, ...) {
    va_list ap;
    fprintf(stderr, "AFMPB input error (%s): ", where);
    va_start(ap, fmt); vfprintf(stderr, fmt, ap); va_end(ap);
    fputc('\n', stderr);
    return -1;
}

static void help(void) {
    puts("AFMPB " AFMPB_VERSION " — linearized Poisson-Boltzmann solver\n"
         "Usage: afmpb --input input.txt [OPTIONS]\n"
         "       afmpb input.txt [OPTIONS]\n"
         "       afmpb --pqr molecule.pqr --meshfile surface.off off [OPTIONS]\n"
         "       afmpb --input - < input.txt\n\n"
         "Options (bare keyword names are also accepted):\n"
         "      --input FILE                   Read configuration; '-' means stdin\n"
         "      --epsmol REAL                  Solute relative permittivity (2)\n"
         "      --epssol REAL                  Solvent relative permittivity (80)\n"
         "      --concentration REAL           Salt concentration in mM (150)\n"
         "      --temperature REAL             Temperature in K (300)\n"
         "      --pqr FILE                     Required PQR input\n"
         "      --meshfile FILE off|msms        Required surface mesh and format\n"
         "      --meshfile automesh vdw|sas [DENSITY PROBE]\n"
         "      --logfile FILE                 Solver log (output.txt)\n"
         "      --threads INT                  Cilk worker thread count (1)\n"
         "      --writeSurfacePotential FILE   Surface data; 'no' disables (no)\n"
         "      --writeReactionField FILE      Reaction potential at atoms (no)\n"
         "      --check-input                  Validate options/paths and print configuration\n"
         "      --help                         Print this help\n"
         "      --version                      Print version\n\n"
         "CLI overrides the input file, independent of option order. Repeated keys\n"
         "within one source use the last value. Paths are relative to the working\n"
         "directory. Keywords ignore case. Only the ten named solver keys are\n"
         "accepted; legacy aliases and single-letter flags are unsupported.\n"
         "With no arguments, read ./input.txt if present, otherwise piped stdin.\n"
         "Config files accept one key per line, quoted values and #/! comments.");
}

static const char *keyname(const char *arg) {
    if (!strncmp(arg,"--",2)) return arg+2;
    return arg;
}

static int number(const char *s, double *out, const char *where) {
    char *end;
    errno=0; *out=strtod(s,&end);
    if (!*s || *end || errno || !isfinite(*out)) return fail(where,"invalid finite number '%s'",s);
    return 0;
}

static int integer(const char *s, int *out, const char *where) {
    char *end; long value;
    errno=0; value=strtol(s,&end,10);
    if (!*s || *end || errno || value<1 || value>INT_MAX) return fail(where,"expected a positive integer, got '%s'",s);
    *out=(int)value; return 0;
}

static int pathval(char *dest,const char *src,const char *where,int optional) {
    if (optional && (!strcasecmp(src,"no") || !strcasecmp(src,"none") || !strcasecmp(src,"empty"))) src="";
    if (strlen(src)>=AFMPB_PATH_MAX) return fail(where,"path is too long (limit %d bytes)",AFMPB_PATH_MAX-1);
    if (!*src && !optional) return fail(where,"empty path");
    strcpy(dest,src); return 0;
}

static int option(AFMPBConfig *c,const char *raw,int n,char **v,int *used,const char *where) {
    const char *k=keyname(raw);
    double *d=NULL;
    *used=0;
    if (!strcasecmp(k,"check-input")) {c->check_input=1;return 0;}
    if (!strcasecmp(k,"epsmol")) d=&c->epsmol;
    else if (!strcasecmp(k,"epssol")) d=&c->epssol;
    else if (!strcasecmp(k,"concentration")) d=&c->concentration;
    else if (!strcasecmp(k,"temperature")) d=&c->temperature;
    else if (strcasecmp(k,"pqr") && strcasecmp(k,"meshfile") && strcasecmp(k,"logfile") &&
             strcasecmp(k,"threads") && strcasecmp(k,"writeSurfacePotential") &&
             strcasecmp(k,"writeReactionField"))
        return fail(where,"unknown option '%s'",raw);
    if (n<1) return fail(where,"missing value for '%s'",raw);
    *used=1;
    if (d) return number(v[0],d,where);
    if (!strcasecmp(k,"threads")) return integer(v[0],&c->threads,where);
    if (!strcasecmp(k,"pqr")) return pathval(c->pqr,v[0],where,0);
    if (!strcasecmp(k,"logfile")) return pathval(c->logfile,v[0],where,0);
    if (!strcasecmp(k,"writeSurfacePotential")) return pathval(c->surface,v[0],where,1);
    if (!strcasecmp(k,"writeReactionField")) return pathval(c->reaction,v[0],where,1);
    if (n<2) return fail(where,"meshfile requires FILE FORMAT (off or msms)");
    *used=2;
    if (!strcasecmp(v[0],"automesh")) {
        c->automesh=1;c->meshfmt=0;c->density=5;c->mesh[0]='\0';
        if (!strcasecmp(v[1],"vdw")) c->probe=0;
        else if (!strcasecmp(v[1],"sas")) c->probe=1.4;
        else return fail(where,"automesh surface must be vdw or sas");
        if (n>2 && (isdigit((unsigned char)v[2][0]) || v[2][0]=='.' ||
                    (v[2][0]=='-' && (isdigit((unsigned char)v[2][1]) || v[2][1]=='.')))) {
            if (n<4) return fail(where,"automesh requires both DENSITY and PROBE when supplied");
            *used=4;
            if (number(v[2],&c->density,where) || number(v[3],&c->probe,where)) return -1;
        }
        return 0;
    }
    c->automesh=0;
    if (!strcasecmp(v[1],"off")) c->meshfmt=2;
    else if (!strcasecmp(v[1],"msms")) c->meshfmt=1;
    else return fail(where,"unknown mesh format '%s'; expected off or msms",v[1]);
    return pathval(c->mesh,v[0],where,0);
}

/* In-place tokenization: no shell expansion or command evaluation. */
static int tokens(char *s,char **v,int cap,const char *where) {
    char *r=s,*w=s; int n=0;
    while (*r) {
        while (isspace((unsigned char)*r)) ++r;
        if (!*r || *r=='#' || *r=='!') break;
        if (n==cap) return fail(where,"too many values on this line");
        v[n++]=w;
        char quote=0;
        while (*r) {
            char ch=*r++;
            if (quote) {if(ch==quote) quote=0; else *w++=ch;}
            else if (ch=='\'' || ch=='\"') quote=ch;
            else if (ch=='#' || ch=='!') {--r;break;}
            else if (isspace((unsigned char)ch)) break;
            else *w++=ch;
        }
        if (quote) return fail(where,"unterminated quoted value");
        int comment=(*r=='#' || *r=='!');
        *w++='\0';
        if (comment) break;
    }
    return n;
}

static int read_config(AFMPBConfig *c,const char *path) {
    FILE *f=!strcmp(path,"-")?stdin:fopen(path,"r");
    if (!f) return fail(path,"cannot read input file: %s",strerror(errno));
    char *line=NULL;size_t cap=0;ssize_t len;int lineno=0,result=0;
    while ((len=getline(&line,&cap,f))>=0) {
        char where[AFMPB_PATH_MAX+40],*v[10];int n,used;
        snprintf(where,sizeof(where),"%s:%d",path,++lineno);
        if (memchr(line,'\0',(size_t)len)) {result=fail(where,"NUL byte in text input");break;}
        /* Accept UTF-8 BOM and CRLF without changing the source file. */
        char *start=line;
        if (lineno==1 && len>=3 && !memcmp(line,"\xef\xbb\xbf",3)) start+=3;
        n=tokens(start,v,10,where);
        if (n<0) {result=-1;break;}
        if (!n) continue;
        if (!strcasecmp(keyname(v[0]),"input")) {result=fail(where,"nested input files are not supported");break;}
        if (option(c,v[0],n-1,v+1,&used,where)) {result=-1;break;}
        if (used!=n-1) {result=fail(where,"unexpected extra values after '%s'",v[0]);break;}
    }
    if (ferror(f)) result=fail(path,"error reading configuration");
    free(line);if(f!=stdin)fclose(f);return result;
}

static int same_file(const char *a,const char *b) {
    struct stat sa,sb;char ra[AFMPB_PATH_MAX],rb[AFMPB_PATH_MAX];
    if (!strcmp(a,b)) return 1;
    if (!stat(a,&sa) && !stat(b,&sb) && sa.st_dev==sb.st_dev && sa.st_ino==sb.st_ino) return 1;
    const char *paths[2]={a,b};char *resolved[2]={ra,rb};
    for(int i=0;i<2;i++) {
        if (realpath(paths[i],resolved[i])) continue;
        char copy[AFMPB_PATH_MAX],parent[AFMPB_PATH_MAX];strcpy(copy,paths[i]);
        char *base=strrchr(copy,'/');const char *name=copy,*dir=".";
        if(base){*base='\0';name=base+1;dir=*copy?copy:"/";}
        if(!realpath(dir,parent) || snprintf(resolved[i],AFMPB_PATH_MAX,"%s/%s",parent,name)>=AFMPB_PATH_MAX)return 0;
    }
    return !strcmp(ra,rb);
}

static int validate(const AFMPBConfig *c) {
    if (c->epsmol<=0 || c->epssol<=0 || c->temperature<=0) return fail("parameters","epsmol, epssol and temperature must be positive");
    if (c->concentration<0) return fail("parameters","concentration must be nonnegative (mM)");
    if (c->fmmaccuracy!=3 && c->fmmaccuracy!=6) return fail("parameters","fmmaccuracy must be 3 or 6");
    if (c->automesh && (c->density<2 || c->probe<0)) return fail("parameters","automesh density must be >=2 and probe >=0");
    if (!*c->pqr || c->meshfmt<0) return fail("parameters","pqr and meshfile are required; see --help");
    const char *inputs[3]={c->pqr,c->automesh?"":c->mesh,!strcmp(c->input,"-")?"":c->input};
    const char *outputs[3]={c->logfile,c->surface,c->reaction};
    for(int i=0;i<3;i++) if(*inputs[i]) {
        struct stat st;
        if(stat(inputs[i],&st) || !S_ISREG(st.st_mode) || access(inputs[i],R_OK)) return fail(inputs[i],"input must be a readable regular file");
    }
    for(int i=0;i<3;i++) if(*outputs[i]) {
        for(int j=0;j<3;j++) if(*inputs[j] && same_file(outputs[i],inputs[j])) return fail("paths","output '%s' would overwrite input '%s'",outputs[i],inputs[j]);
        for(int j=0;j<i;j++) if(*outputs[j] && same_file(outputs[i],outputs[j])) return fail("paths","output files must be distinct: '%s'",outputs[i]);
        char parent[AFMPB_PATH_MAX];strcpy(parent,outputs[i]);char *slash=strrchr(parent,'/');
        if(slash){*slash='\0';if(!*parent)strcpy(parent,"/");}else strcpy(parent,".");
        struct stat st;
        if(stat(parent,&st) || !S_ISDIR(st.st_mode) || access(parent,W_OK))return fail(outputs[i],"output directory must exist and be writable");
        if(!stat(outputs[i],&st) && (!S_ISREG(st.st_mode) || access(outputs[i],W_OK)))return fail(outputs[i],"output must be a writable regular file");
    }
    return 0;
}

void AFMPBPrintConfig(FILE *f,const AFMPBConfig *c) {
    fprintf(f,"# AFMPB %s effective configuration (paths relative to current directory)\n"
            "epsmol %.17g\nepssol %.17g\nconcentration %.17g\ntemperature %.17g\n"
            "pqr \"%s\"\n",AFMPB_VERSION,c->epsmol,c->epssol,c->concentration,c->temperature,c->pqr);
    if(c->automesh)fprintf(f,"meshfile automesh %s %.17g %.17g\n",c->probe>0?"sas":"vdw",c->density,c->probe);
    else fprintf(f,"meshfile \"%s\" %s\n",c->mesh,c->meshfmt==2?"off":"msms");
    fprintf(f,"logfile \"%s\"\nthreads %d\nwriteSurfacePotential \"%s\"\nwriteReactionField \"%s\"\n",
            c->logfile,c->threads,*c->surface?c->surface:"no",*c->reaction?c->reaction:"no");
}

int AFMPBLoadConfig(int argc,char **argv,AFMPBConfig *c) {
    memset(c,0,sizeof(*c));
    c->epsmol=2;c->epssol=80;c->concentration=150;c->temperature=300;
    c->gamma=0.0251;c->density=5;c->threads=1;c->fmmaccuracy=6;c->meshfmt=-1;
    strcpy(c->logfile,"output.txt");
    for(int i=1;i<argc;i++) {
        if(!strcmp(argv[i],"--help")){help();return 1;}
        if(!strcmp(argv[i],"--version")){puts("AFMPB " AFMPB_VERSION " (Intel Cilk Plus; C + Fortran)");return 1;}
    }
    /* Parse CLI once into a disposable copy to locate input without mistaking
     * an option value for a keyword; replay after the configuration is loaded. */
    AFMPBConfig cli=*c;
    for(int i=1;i<argc;i++) {
        const char *key=keyname(argv[i]);int used;
        if(!strcasecmp(key,"input")) {
            if(i+1==argc)return fail("command line","missing input filename");
            if(*c->input)return fail("command line","only one input file is allowed");
            if(pathval(c->input,argv[++i],"command line",0))return -1;
        } else if(i==1 && argv[i][0]!='-' && (strstr(argv[i],".txt") || access(argv[i],R_OK)==0)) {
            if(pathval(c->input,argv[i],"command line",0))return -1;
        } else {
            if(option(&cli,argv[i],argc-i-1,argv+i+1,&used,"command line"))return -1;
            i+=used;
        }
    }
    if(argc==1) {
        if(access("input.txt",R_OK)==0)strcpy(c->input,"input.txt");
        else if(!isatty(STDIN_FILENO))strcpy(c->input,"-");
        else {help();return fail("parameters","provide an input file or --pqr and --meshfile");}
    }
    if(*c->input && read_config(c,c->input))return -1;
    for(int i=1;i<argc;i++) {
        int used;
        if(!strcasecmp(keyname(argv[i]),"input")){++i;continue;}
        if(i==1 && !strcmp(argv[i],c->input))continue;
        if(option(c,argv[i],argc-i-1,argv+i+1,&used,"command line"))return -1;
        i+=used;
    }
    if(validate(c))return -1;
    if(c->check_input){AFMPBPrintConfig(stdout,c);return 1;}
    return 0;
}
