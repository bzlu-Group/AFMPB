/*
 * =====================================================================================
 *
 *       Filename:  mesh.c
 *
 *    Description:  This file is to discretize the VDW/SAS surface into 
 *                  some patches
 *
 *        Created:  2013年06月22日 15时50分27秒
 *       Revision:  none
 *       Compiler:  icc
 *
 *         Author:  YOUR NAME (), 
 *        Company:  
 *
 * =====================================================================================
 */
#include<stdio.h>
#include<math.h>
#include<stdlib.h>
#define M_PI 3.14159265358
void meshg(double d,double *zsou,double *rad,int *nnode,double *pq,double *vn,double *are,double *arepn,double *are3,double *px,int *ipt1,double *nrm1,double *xwt1,double *S,double *V)
// input:  
//       zsou:   atomic coordinates
//        rad:   atomic radius
//          d:   controle the mesh desity parameters
//      nnode:   the number of patches

// output:
//        px:    the coordinates of patches
//      nrm1:    the normal direction of patches
//      xwt1:    the Gauss wights of patches
//        pq:    the coordinates of elements
//       vn :    the normal direction of elements 



{
  double rp[3],rc,p[5],v[4][5];
  double x[1000],y[2000],xz,x0[1000],vol,pi1,pi2,are0;
  int i,b[60],n,m,k1,k2,cou,j,z,num,ngauss,u0,u1,u2;
  double scale=1/0.985;
  are0=1.0/d; 
  xz=0.0;
  vol=0.0;
  num=0;
  ngauss=0;
  
  for(i=0;i< *nnode;i++)
  { 
    cou=0;
    for(j=0;j< *nnode;j++) // find out intersect with sphere[i]
    { 
      if(j==i) continue;
       k1=3*i;
       k2=3*j;
      rp[0]=zsou[k1]-zsou[k2];
      rp[1]=zsou[k1+1]-zsou[k2+1];
      rp[2]=zsou[k1+2]-zsou[k2+2];
      rc=rp[0]*rp[0]+rp[1]*rp[1]+rp[2]*rp[2];
      rc=sqrt(rc); 
      if(rc< rad[i]+rad[j]) 
         b[++cou]=j;
    }
      n=sqrt(rad[i]*rad[i]*2*M_PI/are0); if(n<5) n=5 ; if(n>600) n=600;
      m=2*n;
      pi1=M_PI/m;
      pi2=rad[i]*rad[i]*4*M_PI/n/m;
      pi2 *=scale;
      x[1]=-M_PI/2;
      for(z=2;z<=n+1;z++)
       x[z]=asin(-1+(z-1)*2.0/n);
      x0[1]=(x[1]+2*x[2])/3;
      for(z=2;z<n;z++)
      x0[z]=(x[z+1]+x[z])/2;
      x0[n]=(x[1+n]+2*x[n])/3;
      for(z=1;z<=m;z++)
      y[z]=pi1*(z-1)*2;
     
      for (k1=1;k1<=n;k1++)
        
        for(k2=1;k2<=m;k2++)
         {
         u0=3*num; u1=3*ngauss;
         vn[u0]=cos(x0[k1])*cos(y[k2]);
         vn[u0+1]=cos(x0[k1])*sin(y[k2]);
         vn[u0+2]=sin(x0[k1]);
         pq[u0] =rad[i]*vn[u0]+zsou[3*i];
         pq[u0+1] =rad[i]*vn[u0+1]+zsou[3*i+1];
         pq[u0+2] =rad[i]*vn[u0+2]+zsou[3*i+2];

         for(j=1;j<=cou;j++)
          {u2=3*b[j];  
           rp[0]=pq[u0]-zsou[u2];
           rp[1]=pq[u0+1]-zsou[u2+1];
           rp[2]=pq[u0+2]-zsou[u2+2];
           rc=rp[0]*rp[0]+rp[1]*rp[1]+rp[2]*rp[2];
           rc=sqrt(rc); 
           if(rc<rad[b[j]]) break;
          }
         if(j>cou) 
         {
          u0=3*num;
          are[num]=pi2;
          xz=xz+are[num];
          p[1]=pi2/4*(sin(x[k1+1])-sin(x0[k1]))*n;
          p[2]=p[1];
          p[3]=pi2/4*(sin(x0[k1])-sin((x[k1])))*n;
          p[4]=p[3];
          v[1][1]=cos((x0[k1]+x[k1+1])/2)*cos(y[k2]-pi1);
          v[2][1]=cos((x0[k1]+x[k1+1])/2)*sin(y[k2]-pi1);
          v[3][1]=sin((x0[k1]+x[k1+1])/2);
          v[1][2]=cos((x0[k1]+x[k1+1])/2)*cos(y[k2]+pi1);
          v[2][2]=cos((x0[k1]+x[k1+1])/2)*sin(y[k2]+pi1);
          v[3][2]=sin((x0[k1]+x[k1+1])/2);
          v[1][3]=cos((x0[k1]+x[k1])/2)*cos(y[k2]-pi1);
          v[2][3]=cos((x0[k1]+x[k1])/2)*sin(y[k2]-pi1);
          v[3][3]=sin((x0[k1]+x[k1])/2);
          v[1][4]=cos((x0[k1]+x[k1])/2)*cos(y[k2]+pi1);
          v[2][4]=cos((x0[k1]+x[k1])/2)*sin(y[k2]+pi1);
          v[3][4]=sin((x0[k1]+x[k1])/2);
          are3[u0]=p[1]*v[1][1]+p[2]*v[1][2]+p[3]*v[1][3]+p[4]*v[1][4];
          are3[u0+1]=p[1]*v[2][1]+p[2]*v[2][2]+p[3]*v[2][3]+p[4]*v[2][4];
          are3[u0+2]=p[1]*v[3][1]+p[2]*v[3][2]+p[3]*v[3][3]+p[4]*v[3][4];
          arepn[num]=are3[u0]*are3[u0]+are3[u0+1]*are3[u0+1]+are3[u0+2]*are3[u0+2];
          arepn[num]=sqrt(arepn[num]);
          are3[u0]=are3[u0]/arepn[num];
          are3[u0+1]=are3[u0+1]/arepn[num];
          are3[u0+2]=are3[u0+2]/arepn[num];
          vol=vol+are3[u0]*pq[u0]/3*pi2;
          vol=vol+are3[u0+1]*pq[u0+1]/3*pi2;
          vol=vol+are3[u0+2]*pq[u0+2]/3*pi2;
          ipt1[num++]=ngauss;
          u2=3*i;
          u1 =3*ngauss;
          px[u1]   =rad[i]*v[1][1]+zsou[u2  ];
          px[u1+1] =rad[i]*v[2][1]+zsou[u2+1];
          px[u1+2] =rad[i]*v[3][1]+zsou[u2+2];
          nrm1[u1]    =v[1][1];
          nrm1[u1+1]  =v[2][1];
          nrm1[u1+2]  =v[3][1];
          xwt1[ngauss++]=p[1];
          u1 =3*ngauss;
          px[u1]   =rad[i]*v[1][2]+zsou[u2  ];
          px[u1+1] =rad[i]*v[2][2]+zsou[u2+1];
          px[u1+2] =rad[i]*v[3][2]+zsou[u2+2];
          nrm1[u1]    =v[1][2];
          nrm1[u1+1]  =v[2][2];
          nrm1[u1+2]  =v[3][2];
          xwt1[ngauss++]=p[1];
          u1 =3*ngauss;
          px[u1]   =rad[i]*v[1][3]+zsou[u2  ];
          px[u1+1] =rad[i]*v[2][3]+zsou[u2+1];
          px[u1+2] =rad[i]*v[3][3]+zsou[u2+2];
          nrm1[u1]    =v[1][3];
          nrm1[u1+1]  =v[2][3];
          nrm1[u1+2]  =v[3][3];
          xwt1[ngauss++]=p[3];
          u1 =3*ngauss;
          px[u1]   =rad[i]*v[1][4]+zsou[u2  ];
          px[u1+1] =rad[i]*v[2][4]+zsou[u2+1];
          px[u1+2] =rad[i]*v[3][4]+zsou[u2+2];
          nrm1[u1]    =v[1][4];
          nrm1[u1+1]  =v[2][4];
          nrm1[u1+2]  =v[3][4];
          xwt1[ngauss++]=p[3];
         }
      }
  }
 ipt1[num]=ngauss;
 *S=xz;
  *S /=scale;
 *V=vol;
  *V /=scale;
//  printf("total are: %lf  total vol: %lf  \n",xz,vol);
}



void gtmeshg(double *d,double *zsou,double *rad,int *nnode,int *npts,int *ngg)
// This function used to obtain how many vertexes and elements in mesh
// for allocate memory to store the element information.
{
  double rp[3],rc,pq[3],vn[3];
  double x[1000],y[2000],x0[1000],pi1,pi2,are0;
  int i,b[60],n,m,k1,k2,cou,j,z,num,ngauss,u2;
  
  are0 = 1.0/ *d;
  num=0;
  ngauss=0;
  
  for(i=0;i< *nnode;i++)
  { 
    cou=0;
    for(j=0;j< *nnode;j++)
    { 
      if(j==i) continue;
       k1=3*i;
       k2=3*j;
      rp[0]=zsou[k1]-zsou[k2];
      rp[1]=zsou[k1+1]-zsou[k2+1];
      rp[2]=zsou[k1+2]-zsou[k2+2];
      rc=rp[0]*rp[0]+rp[1]*rp[1]+rp[2]*rp[2];
      rc=sqrt(rc); 
      if(rc< rad[i]+rad[j]) 
      {
         b[++cou]=j;
         if(cou >60 ) { printf("too many sphere \n"); exit(0);}
      }
    }
      n=sqrt(rad[i]*rad[i]*2*M_PI/are0); if(n<5) n=5 ; if(n>600) n=600;
      m=2*n;
      pi1=M_PI/m;
      pi2=rad[i]*rad[i]*4*M_PI/n/m;
      x[1]=-M_PI/2;
      for(z=2;z<=n+1;z++)
       x[z]=asin(-1+(z-1)*2.0/n);
      x0[1]=(x[1]+2*x[2])/3;
      for(z=2;z<n;z++)
      x0[z]=(x[z+1]+x[z])/2;
      x0[n]=(x[1+n]+2*x[n])/3;
      for(z=1;z<=m;z++)
      y[z]=pi1*(z-1)*2;
      for (k1=1;k1<=n;k1++)
        for(k2=1;k2<=m;k2++)
         {
         vn[0]=cos(x0[k1])*cos(y[k2]);
         vn[1]=cos(x0[k1])*sin(y[k2]);
         vn[2]=sin(x0[k1]);
         pq[0] =rad[i]*vn[0]+zsou[3*i];
         pq[1] =rad[i]*vn[1]+zsou[3*i+1];
         pq[2] =rad[i]*vn[2]+zsou[3*i+2];
         for(j=1;j<=cou;j++)
          {u2=3*b[j];  
           rp[0]=pq[0]-zsou[u2];
           rp[1]=pq[1]-zsou[u2+1];
           rp[2]=pq[2]-zsou[u2+2];
           rc=rp[0]*rp[0]+rp[1]*rp[1]+rp[2]*rp[2];
           rc=sqrt(rc); 
           if(rc<rad[b[j]]) break;
          }
         if(j>cou)  {  num++;  ngauss +=4; }
      }
    }
*npts=num;
*ngg=ngauss;
return;
}


void radius(double *r, int ncharge,double probe)
// If VDW surface, the probe will be zero.
{
  int i;
   for(i=0;i< ncharge; i++)
       r[i] +=probe;
 return;
} 

