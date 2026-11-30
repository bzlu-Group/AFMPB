#define _BSD_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include<cilk/cilk.h>
#include<cilk/cilk_api.h>
#include<sys/time.h>
#include "afmpb.h"

extern FILE *OUT;
int ParseCommandLine(int argc, char **argv, char * const input, char * const output, 
		     char * const surfp, char * const vmesh, char * const volp,int *automesh,double *v_area)

// read the parameters from command line 
{
  char nthreads[5];
  // Setup default parameters
  strcpy(input, "input.txt");
  strcpy(output, "output.txt");
  strcpy(surfp, "surfp.dat");
  strcpy(vmesh, "vmesh.dat");
//  strcpy(volp, "volp.dat");
//  *automesh=0;
//  *v_area=0.005;
//  strcpy(nthreads,"1");
  // Parse available command line options if argc > 1. 
  if (argc > 1) {
    for (int i = 1; i < argc; i++) {
      if (argv[i][0] == '-') {
	switch (argv[i][1]) {
	case 'i':
	  strcpy(input, argv[++i]);
	  break;       	  
	case 'o':
	  strcpy(output, argv[++i]);
	  break;		  
	case 's':
	  strcpy(surfp, argv[++i]);
	  break;		  
	case 'm':
//	  strcpy(vmesh, argv[++i]);         
          *automesh=1;
          if(i<argc-1){
          if(argv[i+1][0]!='-')
          *v_area= atof(argv[++i]) ;
           }
	  break;		  
	case 'p':
	  strcpy(volp, argv[++i]);
	  break;
        case 't':
          strcpy(nthreads,argv[++i]);
          if (0!= __cilkrts_set_param("nworkers",nthreads))   
           // dynamicly setting working threads ;defalt setted 1 
         {
          printf("Failed to set worker count\n");
         return -1 ;
         }
		  
	default:
	  break;
	}
      }
    }   
  }
  return 0; 
}
int SetParameters(const char *const input, int *meshfmt, char *const fpqr,
char *const meshf, double *gamma,double *b, double *beta, int *automesh, 
double *density, double *probe,char *surfp,int *isurfp,char *output){

FILE *fp;
int i;
//double di,de,concentration,temerature,gamma,beta,v_area,probe;
char Temp[100],str[20],c1[20],c2[20],threads[20];
char name[13][30]={"epsmol","epssol","concentration",
 "temp","gamma","b","pressure","pqr",
 "meshfile","logfile","threads","write","fmmaccuracy"};
//set defaults value
 di=2.0; de=80.0; concentration=150;
 temperature=300; *gamma=0.0251; *b=0.0; *beta=0.0;
 FMMACCURACY=3; *density=5; *probe=0.0;
  fp=fopen(input,"r");
  if(fp==NULL) ERRMSG("cannot open input file");

  fgets(Temp,100,fp);
  while(!feof(fp)){
   sscanf(Temp,"%s",str);
   for(i=0;i<13;i++){
   if(strcmp(str,name[i])==0)
   {
   switch(i){
    case 0:     sscanf(Temp,"epsmol%lf",&di); 
                break;
    case 1:     sscanf(Temp,"epssol%lf",&de); 
                break;
    case 2:     sscanf(Temp,"concentration%lf",&concentration); 
                break;
    case 3:     sscanf(Temp,"temp%lf",&temperature); 
                break;
    case 4:     sscanf(Temp,"gamma%lf",gamma); 
                break;
    case 5:     sscanf(Temp,"b%lf",b);
                break;
    case 6:     sscanf(Temp,"pressure%lf",beta); 
                break;
    case 7:     sscanf(Temp,"pqr%s",fpqr); 
                break;
    case 8:     sscanf(Temp,"meshfile%s",meshf); 
                if(strcmp(meshf,"automesh")==0){ 
                *automesh=1;
                *meshfmt=0;
                sscanf(Temp,"%s%s%s%lf%lf",str,meshf,c1,density,probe);
                if(*density<2) *density=2;
                if(*probe<0.001)  *probe= 0.0;}
                else{ *automesh=0; 
                 sscanf(Temp,"%s%s%s",str,meshf,c1);
                 if(strcmp(c1,"MSMS")==0||strcmp(c1,"msms")==0)
                 *meshfmt=1;
                 else if(strcmp(c1,"OFF")==0||strcmp(c1,"off")==0)
                 *meshfmt=2;
                 else ERRMSG("The mesh format is not specified");
                 }
                break;
    case 9:     sscanf(Temp,"%s%s",str,output); 
                break;
    case 10:     sscanf(Temp,"%s%s",str,threads);
                if (0!= __cilkrts_set_param("nworkers",threads))
                { ERRMSG("Failed to set worker count"); return -1;} 
                break;
    case 11:    sscanf(Temp,"%s%s",str,surfp); 
                if(strcmp(surfp,"no")==0||strcmp(surfp,"No")==0||strcmp(surfp,"NO")==0
                ||strcmp(surfp,"nO")==0||strcmp(surfp,"empty")==0) 
                *isurfp=0; 
                else *isurfp=1; 
                break;
    case 12:    sscanf(Temp,"%s%d",str,&FMMACCURACY); 
                break;
    default: 
                break;
    
   }
   continue;
  }
 }
   fgets(Temp,100,fp);
   }

  concentration = MAX(concentration, 1e-10); 
  dei = de/di; 
  kap = sqrt(2.528639884*concentration/de/temperature); 

  if (*meshfmt ==1 ) {
    cut1 = 0.05;
    cut2 = 0.2;
  } else  if ( *meshfmt ==0) {
    cut1 = 0.1;
    cut2 = 0.0001;
} else {
    cut1 = 0.01;
    cut2 = 0.1;
  } 

 if(*meshfmt==0)
    *automesh=1;

  sigma = 0.001; 
//  FMMACCURACY=3;
  if (FMMACCURACY == 3) {
    g_pterms = 9;
    g_nlambs = 9;
    g_pgsz = pow(g_pterms + 1, 2);
  } else if (FMMACCURACY == 6) {
    g_pterms = 18;
    g_nlambs = 18;
    g_pgsz = pow(g_pterms + 1, 2);
  } else {
    ERRMSG("wrong FMM accuracy");
    return -1;
  }

  fclose(fp);
return 0;
}

int ProcessPQRFile(const char * const fname)
{
  // Function ProcessPQRFile parses the input PQR file and extracts
  // all the lines starting with either ATOM or HETATM into a
  // processed file called processed.pqr. The number of point charges
  // inside the molecule is returned by counting the number of lines
  // in the processed PQR file. 
  FILE *pf1, *pf2; 
  char command[200],*c1="ATOM",*c2="HEATOM",atom[20]; 
  int ncharge=0; 
//  char pqr[200];
  double t;
  t=time();
  sprintf(pqr,"%lf",t);
  
  pf1=fopen(fname,"r");
  pf2=fopen(pqr,"w");
  if(pf1==NULL||pf2==NULL){
  ERRMSG("cannot open pqr file\n");
  return -1;}
  
  fgets(command,200,pf1);
   while(!feof(pf1)){
    sscanf(command,"%s",atom);
    if(strcmp(atom,c1)!=0 && strcmp(atom,c2)!=0){
    fgets(command,200,pf1);
    continue;
    }else{
    fprintf(pf2,"%s",command);
    ncharge++; 
    fgets(command,200,pf1);
  }
 }
 fclose(pf1);
 fclose(pf2);
 return ncharge;

}

double memcomput(char *commandname)
// This function used to track the 
// memory sumption. 
// 

{
FILE *pf;
char command[200],*line,buf[100];
double mem;
sprintf(command,"cat /proc/`pgrep %s`/status|grep %s |awk \' {print $2}\'",commandname+2,"VmData");

  pf = popen(command, "r"); 

  if (pf == NULL) {
    ERRMSG("cannot compute memory");
    return -1;
  } else {
  line=fgets(buf,1000,pf);
  sscanf(line,"%lf",&mem);
  mem /=1024.0;
 }
 pclose(pf);
 return mem;
}
void ReadPQRFile(const int ncharges, double * const xq, 
		 double * const q, double * const r)
{
  FILE *pf; 
  pf = fopen(pqr, "r"); 
  if (pf == NULL) {
    ERRMSG("cannot open processed PQR file");
    exit(-1);
  }

  char temp[100]; 
  for (int k = 0; k < ncharges; k++) {
    int j = k*3;  
    fgets(temp, 100, pf); 
    sscanf(temp+30, "%lf%lf%lf%lf%lf", 
	   xq + j, xq + j + 1, xq + j + 2, q + k, r + k);
//    sscanf(temp, "%s%d%s%s%d%lf%lf%lf%lf%lf", atom, &num, atom1, res, &nres, 
//	   xq + j, xq + j + 1, xq + j + 2, q + k, r + k);
  }

  fclose(pf); 
  if( remove(pqr) ) ERRMSG("cannot delete the processed.pqr");
}

void ReadMeshFile(const char * const fname, double **p_, int **node_, double **vnp_, 
		  const int meshfmt, int *npts, int *nelems)
{
  FILE *pf; 
  pf = fopen(fname, "r"); 
  if (pf == NULL) {
    ERRMSG("cannot open mesh file");
    exit(-1);
  }

  // Read the first line of the mesh file and get the number of points
  // and the number of elements. 
  char temp[100],*c1="%",*c2="#",*c3="OFF",xx[10]; 
  while(1){
  fgets(temp, 100, pf); 
  sscanf(temp,"%s",xx);
      if(strcmp(xx,c1)==0 ||strcmp(xx,c2)==0||strcmp(xx,c3)==0)
     continue;
     else 
      {  sscanf(temp, "%d%d", npts, nelems); break;}
   }
  double *p   = (double *)calloc(3*(*npts), sizeof(double)); 
  double *vnp = (double *)calloc(3*(*npts), sizeof(double)); 
  int *node   = (int *)calloc(3*(*nelems), sizeof(int)); 
  if (p == NULL || vnp == NULL || node == NULL) {
    ERRMSG("memory allocation failure");
    exit(-1);
  }

  if (meshfmt == 1) {
    for (int i = 0; i < *npts; i++) {
      int j = 3*i;
      fgets(temp, 100, pf);
      sscanf(temp, "%lf%lf%lf%lf%lf%lf", p + j, p + j + 1, p + j + 2, 
	     vnp + j, vnp + j + 1, vnp + j + 2);	
//      sscanf(temp, "%lf%lf%lf", p + j, p + j + 1, p + j + 2);
//      vnp[j]=p[j]/5; vnp[j+1]=p[j+1]/5; vnp[j+2]=p[j+2]/5;
    }
  }
  
  if(meshfmt == 2) {
    for (int i = 0; i < *npts; i++) {
      int j = 3*i;
      fgets(temp, 100, pf);
      sscanf(temp, "%lf%lf%lf", p + j, p + j + 1, p + j + 2);
    }
  }

  if(meshfmt == 2) {
    for (int i = 0; i < *nelems; i++) {
      int j = 3*i;
      int k; 
      fgets(temp, 100, pf);
      sscanf(temp,"%d%d%d%d", &k, node + j, node + j + 1, node + j + 2);
    }
  } else {
    for (int i = 0; i < *nelems; i++) {
      int j = 3*i,k;
      fgets(temp, 100, pf);
//      sscanf(temp,"%d%d%d%d", &k,node + j, node + j + 1, node + j + 2);
      sscanf(temp,"%d%d%d", node + j, node + j + 1, node + j + 2);
    }
  }

  if(meshfmt == 2) {
    for (int i = 0; i < *nelems; i++) {
      int j = 3*i;
      node[j]++; 
      node[j + 1]++; 
      node[j + 2]++;
    }
  }
  
  fclose(pf);
  *p_ = p;
  *node_ = node; 
  *vnp_ = vnp; 
}

void renew(double *p,int *n,int nelm)
// make sure the normal direction being outer direction
{
int k,i1,i2,i3;
double a0,b0,c0,x1,x2,x3,y1,y2,y3,z1,z2,z3;
double x21,x31,x32,y21,y31,y32,z21,z31,z32;
double vol=0.0;

for(k=0;k<nelm;k++)
    {
      i1=n[3*k]-1;  i2=n[3*k+1]-1; i3=n[3*k+2]-1;
      x1=p[3*i1] ;  y1=p[3*i1+1] ; z1=p[3*i1+2] ;
      x2=p[3*i2] ;  y2=p[3*i2+1] ; z2=p[3*i2+2] ;
      x3=p[3*i3] ;  y3=p[3*i3+1] ; z3=p[3*i3+2] ;

      x21=x2-x1;    y21=y2-y1;    z21=z2-z1;
      x31=x3-x1;    y31=y3-y1;    z31=z3-z1;
      x32=x3-x2;    y32=y3-y2;    z32=z3-z2;

      a0  =y21*z31-y31*z21;
      b0  =z21*x31-z31*x21;
      c0  =x21*y31-x31*y21;
    vol +=((x1+x2+x3)*a0+(y1+y2+y3)*b0+(z1+z2+z3)*c0)/18.0;
   }

if(vol<0)
{
  for(k=0;k<nelm;k++)
    {  i1=n[3*k]; n[3*k]=n[3*k+2];  n[3*k+2]=i1;}
}
return ;
}

void RemoveIsolatedNodes(const int meshfmt, double * const p, int * const node, 
			 double * const vnp, const int nelems, int *npts)
{
  int *isolated = (int *)calloc(*npts + 1, sizeof(int)); 
  int *nnbr = (int *)calloc(*npts + 1, sizeof(int)); 
  if (isolated == 0 || nnbr == 0) {
    ERRMSG("memory allocation failure");
    exit(-1);
  }

  for (int k = 0; k < nelems; k++) {
    int i1 = node[3*k]; 
    int i2 = node[3*k + 1]; 
    int i3 = node[3*k + 2]; 
    nnbr[i1]++;
    nnbr[i2]++;
    nnbr[i3]++;
  }
  
  int count = 0; 

  for (int k = 1; k <= *npts; k++) {
    if (nnbr[k] == 0) {
      isolated[count++] = k;
    }
  }

  isolated[count] = *npts + 1;
  if (count) {
    for (int k = 0; k < 3*nelems; k++) {
      int m0 = count - 1;
      while (m0 >=0 && node[k] < isolated[m0])
	m0--;
      node[k] -= m0 + 1;
    }

    for (int m0 = 0; m0 < count; m0++) {
      for (int j = isolated[m0] + 1; j < isolated[m0 + 1]; j++) {
	int u0 = 3*(j - m0 - 2);
	int u1 = 3*(j - 1);
	p[u0] = p[u1]; 
	p[u0 + 1] = p[u1 + 1]; 
	p[u0 + 2] = p[u1 + 2]; 
	if (meshfmt == 2) {
	  vnp[u0] = vnp[u1]; 
	  vnp[u0 + 1] = vnp[u1 + 1]; 
	  vnp[u0 + 2] = vnp[u1 + 2]; 
	}
      }
    }
  }

  free(isolated);
  free(nnbr); 
  *npts -= count; 	

}

void ProcessElementGeometry(const int meshfmt, const int npts, const int nelem, 
			    int *node, double *p, double *vn, double *arel, 
			    double *arep, double *arepn, double *arep3, 
			    double *vnp, int *ippt, double *px, double *xnrm, double *xwt,double *S,double *V)
{
  double rp1[3], rp2[3], rp3[3], rpm[3]; 
  double area = 0.0;
  double vol = 0.0;
  int *nne = (int *)calloc(npts + 1, sizeof(int));
  int *idfcl = (int *)calloc(npts + 1, sizeof(int)); 
//  double *ts = (double *)calloc(nelem + 1, sizeof(double)); 
  double *tv = (double *)calloc(nelem + 1, sizeof(double)); 
  if (nne == NULL || idfcl == NULL) {
    ERRMSG("memory allocation failure");
    exit(-1);
  }

  if (meshfmt != 1) {
    cilk_for (int i = 0; i < npts; i++) {
      int j = 3*i; 
      vnp[j] = 0.0;
      vnp[j + 1] = 0.0; 
      vnp[j + 2] = 0.0;
    }
  }

  for (int i = 0; i <= npts; i++) 
    nne[i] = 0; 

  cilk_for (int k = 0; k < nelem; k++) {
    int i1 = node[3*k] - 1; 
    int i2 = node[3*k + 1] - 1;
    int i3 = node[3*k + 2] - 1;
    double x1 = p[3*i1]; 
    double y1 = p[3*i1 + 1]; 
    double z1 = p[3*i1 + 2]; 
    double x2 = p[3*i2]; 
    double y2 = p[3*i2 + 1]; 
    double z2 = p[3*i2 + 2]; 
    double x3 = p[3*i3]; 
    double y3 = p[3*i3 + 1]; 
    double z3 = p[3*i3 + 2]; 
    double x21 = x2 - x1;
    double y21 = y2 - y1; 
    double z21 = z2 - z1;
    double x31 = x3 - x1; 
    double y31 = y3 - y1; 
    double z31 = z3 - z1;
    double x32 = x3 - x2; 
    double y32 = y3 - y2; 
    double z32 = z3 - z2; 
    int u0 = 3*k;
    vn[u0] = y21*z31 - y31*z21; 
    vn[u0 + 1] = z21*x31 - z31*x21; 
    vn[u0 + 2] = x21*y31 - x31*y21;       
    tv[k]  = ((x1 + x2 + x3)*vn[u0] + (y1 + y2 + y3)*vn[u0 + 1] +
	    (z1 + z2 + z3)*vn[u0 + 2])/18.0; 
    double hs = sqrt(vn[u0]*vn[u0] + vn[u0 + 1]*vn[u0 + 1] + vn[u0 + 2]*vn[u0 + 2]);
    arel[k] = hs/2.0; 

    if (hs > 0.00001) {
      vn[u0] /= hs; 
      vn[u0 + 1] /= hs; 
      vn[u0 + 2] /= hs; 

      if (meshfmt != 1) {
	double b = sqrt(x21*x21 + y21*y21 + z21*z21);
	double a = sqrt(x31*x31 + y31*y31 + z31*z31);
	double c = sqrt(x32*x32 + y32*y32 + z32*z32);	  
	vnp[3*i1] += vn[u0]/a/b;
	vnp[3*i1 + 1] += vn[u0 + 1]/a/b;
	vnp[3*i1 + 2] += vn[u0 + 2]/a/b;
    
	vnp[3*i2] += vn[u0]/c/b;
	vnp[3*i2 + 1] += vn[u0 + 1]/c/b;
	vnp[3*i2 + 2] += vn[u0 + 2]/c/b;

	vnp[3*i3] += vn[u0]/a/c;
	vnp[3*i3 + 1] += vn[u0 + 1]/a/c;
	vnp[3*i3 + 2] += vn[u0 + 2]/a/c;
      }
    }      
    nne[i1 + 1]++;
    nne[i2 + 1]++;
    nne[i3 + 1]++;    
//    area += arel[k]; 
  }

    for (int k = 0; k < nelem; k++) {
      vol  += tv[k];
      area += arel[k];
    }
free(tv); 

  if (vol < 0) {
    for (int k = 0; k < nelem; k++) {
      int u0 = 3*k;
      vn[u0] = -vn[u0]; 
      vn[u0 + 1] = -vn[u0 + 1]; 
      vn[u0 + 2] = -vn[u0 + 2];
    }
    
    vol = -vol;
  }

  fprintf(OUT,"%-50s%18.3lfA2\n"
	 "%-50s%18.3lfA3\n", 
	 "... Total area of molecular boundary:", area,
	 "... Total volume of the molecule:", vol);
   *S=area; *V=vol;
  idfcl[0] = 1; 
  for (int i = 1; i <= npts; i++) {
    idfcl[i] = idfcl[i - 1] + nne[i]; 
    nne[i] = 0; 
  }

  int *ne0 = (int *)calloc(idfcl[npts], sizeof(int));
  int *ne1 = (int *)calloc(idfcl[npts], sizeof(int));
  int *ne2 = (int *)calloc(idfcl[npts], sizeof(int)); 
  if (ne0 == NULL || ne1 == NULL || ne2 == NULL) {
    ERRMSG("memory allocation failure");
    exit(-1);
  }

  for (int k = 0; k < nelem; k++) {
    int i1 = node[3*k]; 
    int i2 = node[3*k + 1]; 
    int i3 = node[3*k + 2]; 

    nne[i1]++;
    nne[i2]++;
    nne[i3]++;

    int n1 = nne[i1] + idfcl[i1 - 1] - 1;
    int n2 = nne[i2] + idfcl[i2 - 1] - 1;
    int n3 = nne[i3] + idfcl[i3 - 1] - 1;

    ne0[n1] = k;
    ne0[n2] = k;
    ne0[n3] = k;
    
    ne1[n1] = 2;
    ne1[n2] = 3; 
    ne1[n3] = 1;
    
    ne2[n1] = 3;
    ne2[n2] = 1;
    ne2[n3] = 2;
  }

  int igenus = -(npts - nelem/2 - 2)/2;
  fprintf(OUT,"%-50s%20d\n", "... The genus of surface (holes):", igenus); 

  if(meshfmt != 1) {
    cilk_for(int k = 0; k < npts; k++) {
      double vnpl = sqrt(vnp[3*k]*vnp[3*k] + vnp[3*k + 1]*vnp[3*k + 1] 
			 + vnp[3*k + 2]*vnp[3*k + 2]);
      int u0 = 3*k;
      vnp[u0] /= vnpl;  
      vnp[u0 + 1] /= vnpl;  
      vnp[u0 + 2] /= vnpl; 
    }
  }
 
  cilk_for(int k = 0; k < npts; k++) {
    int u0 = 3*k;      
    arep3[u0] = 0.0;
    arep3[u0 + 1] = 0.0; 
    arep3[u0 + 2] = 0.0; 
    arep[k] = 0.0;      
    for(int j = 1; j <= nne[k + 1]; j++) {  
      int k0 = ne0[idfcl[k] + j - 1];
      arep3[u0] += arel[k0]*vn[3*k0];
      arep3[u0 + 1] += arel[k0]*vn[3*k0 + 1];
      arep3[u0 + 2] += arel[k0]*vn[3*k0 + 2];      
      arep [k] += arel[k0];
    }
    
    arepn[k] = sqrt(arep3[u0]*arep3[u0] + arep3[u0 + 1]*arep3[u0 + 1] 
		    + arep3[u0 + 2]*arep3[u0 + 2]);
   
    arep3[u0] /= arepn[k];
    arep3[u0 + 1] /= arepn[k];
    arep3[u0 + 2] /= arepn[k];
    
    arep[k] /= 3.0;
    arepn[k] /= 3.0;
  }

  int num = 0;
  ippt[0] = 0;
  for (int i = 1; i <= npts; i++) { 
    int u0 = 3*i - 3;        
    double rp1[3],rp2[3],rpm[3];
    rp1[0] = p[u0]; 
    rp1[1] = p[u0 + 1];
    rp1[2] = p[u0 + 2];    
    for (int j = idfcl[i - 1]; j < idfcl[i]; j++) {
      int np2 = ne1[j]; 
      int np3 = ne2[j];
      int np1 = ne0[j];      
      np2 = node[np2 - 1 + 3*np1];
      np3 = node[np3 - 1 + 3*np1];      
      np2 = 3*np2 - 3;
      np3 = 3*np3 - 3;
      rp2[0] = (rp1[0] + p[np2])/2; 
      rp2[1] = (rp1[1] + p[np2 + 1])/2;
      rp2[2] = (rp1[2] + p[np2 + 2])/2; 

      rp3[0] = (rp1[0] + p[np3])/2; 
      rp3[1] = (rp1[1] + p[np3 + 1])/2;
      rp3[2] = (rp1[2] + p[np3 + 2])/2;
      
      rpm[0] = (rp1[0] + p[np2] + p[np3])/3;
      rpm[1] = (rp1[1] + p[np2 + 1] + p[np3 + 1])/3;
      rpm[2] = (rp1[2] + p[np2 + 2] + p[np3 + 2])/3;
      
      int k = 3*num;      
      px[k] = (rp1[0] + rp2[0] + rp3[0])/3.0;
      px[k + 1] = (rp1[1] + rp2[1] + rp3[1])/3.0;
      px[k + 2] = (rp1[2] + rp2[2] + rp3[2])/3.0;
      
      xnrm[k] = vn[3*np1];
      xnrm[k + 1] = vn[3*np1 + 1];
      xnrm[k + 2] = vn[3*np1 + 2];
      
      xwt[num] = arel[np1]/4;
	  
      num++;
      k = 3*num;

      px[k] = (rpm[0] + rp2[0] + rp3[0])/3.0;
      px[k + 1] = (rpm[1] + rp2[1] + rp3[1])/3.0;
      px[k + 2] = (rpm[2] + rp2[2] + rp3[2])/3.0;
      
      xnrm[k] = vn[3*np1];
      xnrm[k + 1] = vn[3*np1 + 1];
      xnrm[k + 2] = vn[3*np1 + 2];
      
      xwt[num] = arel[np1]/12;
      num++;
    }
      
    ippt[i]=num;
  }

  free(ne0);
  free(ne1);
  free(ne2);
  free(idfcl);
  free(nne);

  return;
}

void WritePotential(int automesh,const char * const fname, const int npts, const int nelems,const int * const node, 
		    const double * const p, const double * const vnp, 
		    const double * const f)
{
  FILE *pf; 
  int m=3;
  pf = fopen(fname, "w");
  if (pf == NULL) {
    ERRMSG("cannot open surfp file");
    exit(-1);
  }
  fprintf(pf,"  OFF\n");
  fprintf(pf,"  %d  %d   0\n",npts, nelems);
  for (int i = 0; i < npts; i++) {
    int j = 3*i; 
    fprintf(pf, "%d  %10.4lf %10.4lf %10.4lf %8.4lf %8.4lf %8.4lf %13.8lf %13.8lf\n", 
	    i+1, p[j], p[j + 1], p[j + 2], vnp[j], vnp[j + 1], vnp[j + 2], f[i+npts], f[i]);
  }
  if(!automesh)
  for(int i=0;i<nelems;i++)
  {
  int k=3*i;
   fprintf(pf,"%4d%8d%8d%8d\n",m,node[k],node[k+1],node[k+2]);
  }

  fclose(pf);
}

void prtlicense()
{

   printf("------------------------AFMPB--------------------------------\n");
   printf("Parallelized Adaptive Fast Multipole Poisson-Boltzmann Solver\n");
//   printf("Contact information\n");
//   printf("      Benzhuo Lu(bzlu@lsec.cc.ac.cn)\n       Institute of Computational Mathematics\n       Chinese Academy of Sciences\n         Beijing 100190, China\n");
//  printf("Authors:\n      Benzhuo Lu (bzlu@lsec.cc.ac.cn)\n       Jingfang Huang (huang@amath.unc.edu)\n");
 printf("This program is free software; you can redistribute it and/or\nmodify it under the terms of the GNU General Public\n License as published by the Free Software Foundation;\n version 2 of the License, or (at your option) any later version\n");
 printf("This program is distributed in the hope that it will be useful,\nBut WITHOUT ANY WARRANTY; without even the implied warranty of\nMERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.\n See the GNU General Public License for more details\n\n");
 printf("You should have received a copy of the GNU General \nPublic License along with this program; if not\nwrite to the Free Software Foundation, Inc.,\n675 Mass Ave, Cambridge, MA 02139, USA.\n");
 printf("--------------------------------------------------------\n");
 printf("Parallized AFMPB uses adaptive fast multipole method \nparallized by Intel Cilk library and node-patch \nboundary element method to solve the linearized \nPoisson-Boltzmann equation numerically, and can\noutput the electrostatic potentials,energies\n");

  printf("The linear solver adopts SPARSKIT developed by\nYousef Saad research group at University of Minnesota.\nSPARSKIT is designed as Basic Iterative Solvers\nwith Reverse Communication\n");
 printf("--------------------------------------------------------\n");
 printf("Please cite your use of AFMPB as:\nPeng B, Zhang B, Huang JF, Nikos P.P, Sun XB, Lu BZ.\nParallel AFMPB with automatic surface meshing for\ncaculations of molecular solvation energy\n");
}
