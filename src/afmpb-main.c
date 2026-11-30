#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>  // 新增：用于字符串处理
#include "afmpb.h"
#include "afmpb-config.h"
#include <cilk/cilk_api.h>

FILE * OUT;  

// ======================================================================
// 方法 A：高精度 7 点高斯积分反应场提取 (适用于 automesh == 0)
// ======================================================================
void ComputeReactionFieldAtAtoms_HighPrecision(
    const int nelem, const int * const node, const double * const p, 
    const double * const vn, const double * const arel,
    const int npts, const double * const ff, 
    const int ncharges, const double * const xq, double * const phi_re)
{
  const double xi[] = {0.101286507323456, 0.797426958353087, 0.101286507323456,
                       0.470142064105115, 0.059715871789770, 0.470142064105115, 1.0/3.0};
  const double eta[] = {0.101286507323456, 0.101286507323456, 0.797426958353087,
                        0.470142064105115, 0.470142064105115, 0.059715871789770, 1.0/3.0};
  const double w[] = {0.125939180544827, 0.125939180544827, 0.125939180544827,
                      0.132394152788506, 0.132394152788506, 0.132394152788506, 0.225};

  for (int i = 0; i < ncharges; i++) phi_re[i] = 0.0;

  for (int k = 0; k < nelem; k++) {
    int u0 = 3*k;
    int i1 = node[u0] - 1;
    int i2 = node[u0 + 1] - 1;
    int i3 = node[u0 + 2] - 1;
    
    double nx = vn[u0];
    double ny = vn[u0 + 1];
    double nz = vn[u0 + 2];
    double area = arel[k];

    for (int j = 0; j < 7; j++) {
      double zta = 1.0 - xi[j] - eta[j];
      
      double src_x = p[3*i1]*zta + p[3*i2]*xi[j] + p[3*i3]*eta[j];
      double src_y = p[3*i1 + 1]*zta + p[3*i2 + 1]*xi[j] + p[3*i3 + 1]*eta[j];
      double src_z = p[3*i1 + 2]*zta + p[3*i2 + 2]*xi[j] + p[3*i3 + 2]*eta[j];

      double f_val = ff[i1]*zta + ff[i2]*xi[j] + ff[i3]*eta[j];
      double h_val = ff[i1 + npts]*zta + ff[i2 + npts]*xi[j] + ff[i3 + npts]*eta[j];

      double weight = w[j] * area;

      for (int i = 0; i < ncharges; i++) {
        double dx = xq[3*i] - src_x;
        double dy = xq[3*i + 1] - src_y;
        double dz = xq[3*i + 2] - src_z;
        
        double r2 = dx*dx + dy*dy + dz*dz;
        double r = sqrt(r2);
        double r3 = r * r2;
        
        double G = 1.0 / r;
        double dGdn = (dx*nx + dy*ny + dz*nz) / r3; 
        
        phi_re[i] += (G * h_val * dei - dGdn * f_val) * weight;
      }
    }
  }

  for (int i = 0; i < ncharges; i++) {
    phi_re[i] /= (4.0 * M_PI);
  }
}

// ======================================================================
// 方法 B：一阶节点近似反应场提取 (适用于 automesh == 1)
// ======================================================================
void ComputeReactionFieldAtAtoms_Nodal(const int npts, const double * const p, 
                                       const double * const vnp, const double * const arep,
                                       const double * const ff, const int ncharges, 
                                       const double * const xq, double * const phi_re) 
{
  for (int i = 0; i < ncharges; i++) {
    double phi_i = 0.0;
    double target_x = xq[3*i];
    double target_y = xq[3*i + 1];
    double target_z = xq[3*i + 2];
    
    for (int j = 0; j < npts; j++) {
      double dx = target_x - p[3*j];
      double dy = target_y - p[3*j + 1];
      double dz = target_z - p[3*j + 2];
      
      double r2 = dx*dx + dy*dy + dz*dz;
      double r = sqrt(r2);
      double r3 = r * r2;
      
      double G = 1.0 / r;
      double dGdn = (dx * vnp[3*j] + dy * vnp[3*j + 1] + dz * vnp[3*j + 2]) / r3; 
      
      double f_val = ff[j];
      double h_val = ff[j + npts];
      
      phi_i += (G * h_val * dei - dGdn * f_val) * arep[j];
    }
    phi_re[i] = phi_i / (4.0 * M_PI); 
  }
}


int main(int argc, char **argv)
{
  int ncharges, npts, nelems, *node, meshfmt, *ippt,ngauss;
  int automesh,isurfp; 
  double gamma,b,beta,S,V,v_area,probe; 

  AFMPBConfig cfg;
  const char *output, *surfp, *fpqr, *fmesh, *freacf;

  double *xq, *q, *r, *p, *vnp, *ff, *rh, *gn, *dgn, 
    *vn, *arel, *arep, *arepn, *arep3, *px, *xnrm, *xwt, *phi_re;
  double tic,toc,walltime,t0,t1,t_R,t_M,t_E,t_G,t_P,t_W;

  t0 =time();

  int config_status = AFMPBLoadConfig(argc, argv, &cfg);
  if (config_status > 0) return EXIT_SUCCESS;
  if (config_status < 0) return 2;

  output = cfg.logfile;
  surfp = cfg.surface;
  fpqr = cfg.pqr;
  fmesh = cfg.mesh;
  freacf = cfg.reaction;
  automesh = cfg.automesh;
  meshfmt = cfg.meshfmt;
  isurfp = (*surfp != 0);
  int is_write_re = (*freacf != 0);

  di = cfg.epsmol;
  de = cfg.epssol;
  temperature = cfg.temperature;
  concentration = MAX(cfg.concentration, 1e-10);
  gamma = cfg.gamma;
  b = cfg.b;
  beta = cfg.pressure;
  v_area = cfg.density;
  probe = cfg.probe;
  dei = de / di;
  kap = sqrt(2.528639884 * concentration / de / temperature);
  if (!isfinite(dei) || !isfinite(kap) || kap <= 0) {
    fprintf(stderr, "Parameters produce invalid dielectric ratio or screening constant\n");
    return 2;
  }

  cut1 = (meshfmt == 1) ? 0.05 : ((meshfmt == 0) ? 0.1 : 0.01);
  cut2 = (meshfmt == 1) ? 0.2 : ((meshfmt == 0) ? 0.0001 : 0.1);
  sigma = 0.001;
  FMMACCURACY = cfg.fmmaccuracy;
  g_pterms = (FMMACCURACY == 3) ? 9 : 18;
  g_nlambs = g_pterms;
  g_pgsz = (g_pterms + 1) * (g_pterms + 1);

  {
    char threads_str[32];
    snprintf(threads_str, sizeof(threads_str), "%d", cfg.threads);
    if (0 != __cilkrts_set_param("nworkers", threads_str)) {
      ERRMSG("Failed to set worker count");
      return -1;
    }
  }

  OUT =fopen(output,"w");
 if(OUT ==NULL) 
 {
    ERRMSG("output file cannot open");
    return -1;
 }
  fprintf(OUT,"\n----------------------------------------------------------------------\n"
	 "*          Adaptive Fast Multipole Poisson Boltzmann Solver          *\n"
	 "----------------------------------------------------------------------\n\n");

  printf("AFMPB: %d workers, %.6g mM salt, %.6g K\n",
         __cilkrts_get_nworkers(), cfg.concentration, temperature);
  printf("[1/6] Reading PQR file: %s ... ", fpqr);
  fflush(stdout);

  ncharges = ProcessPQRFile(fpqr); 
  if (ncharges <= 0) {
    ERRMSG("number of charges in the PQR file is nonpositive");
    return -1;
  }

  xq = (double *)calloc(3*ncharges, sizeof(double)); 
  q = (double *)calloc(ncharges, sizeof(double));
  r = (double *)calloc(ncharges, sizeof(double)); 
  phi_re = (double *)calloc(ncharges, sizeof(double)); 
  
  if (xq == NULL || q == NULL || r == NULL || phi_re == NULL) {
    ERRMSG("memory allocation failure");
    return -1;
  }
 tic=time();
  ReadPQRFile(ncharges, xq, q, r); 
 toc=time();
 t_R=toc-tic;
  printf("%d atoms (%.3lfs)\n", ncharges, t_R);
  fflush(stdout);

 if(automesh==0){ 
  printf("[2/6] Reading surface mesh: %s ... ", fmesh);
  fflush(stdout);
 tic=time();
  ReadMeshFile(fmesh, &p, &node, &vnp, meshfmt, &npts, &nelems); 
 toc=time();
 t_M=toc-tic;
  renew(p,node,nelems);
  RemoveIsolatedNodes(meshfmt, p, node, vnp, nelems, &npts);
  printf("%d nodes, %d triangles (%.3lfs)\n", npts, nelems, t_M);
  fflush(stdout);
 
  fprintf(OUT,"----------------------------------------------------------------------\n"
	 "Problem parameters:\n"
	 "%-50s%20d\n"
	 "%-50s%20d\n"
	 "%-50s%20d\n"
         "%-50s%20.3lf\n"
         "%-50s%20.3lf\n"
         "%-50s%19.3lfM\n"
         "%-50s%19.3lfK\n"
         "%-50s%9.3lfkcal/mol.A2\n"
         "%-50s%12.3lfkcal/mol\n"
         "%-50s%9.3lfkcal/mol.A3\n"
         "%-50s%20s\n"
         "%-50s%+20s\n"
         "%-50s%20s\n"
	 "%-50s%20d\n",
	 "... Number of point charges inside the molecule:", ncharges, 
	 "... Number of elements on molecular boundary:", nelems,
	 "... Number of nodes on molecular boundary:", npts,
         "... Solute dielectric:", di,
         "... Solvent dielectric:", de,
         "... bulk salt concentration:",concentration/1000,
         "... Temperature:",temperature,
         "... coefficient of surface tension:",gamma,
         "... constants of b",b,
         "... Pressure:", beta,
         "... PQR file:", fpqr,
         "... MESH file:", fmesh,
         "... logfile:",output,
         "... FMMACCURACY:",FMMACCURACY); 

  vn    = (double *)calloc(3*nelems, sizeof(double));
  arel  = (double *)calloc(nelems, sizeof(double));
  arep  = (double *)calloc(npts, sizeof(double));
  arepn = (double *)calloc(npts, sizeof(double));
  arep3 = (double *)calloc(3*npts, sizeof(double));
  px    = (double *)calloc(18*nelems, sizeof(double));
  xnrm  = (double *)calloc(18*nelems, sizeof(double));
  xwt   = (double *)calloc(6*nelems, sizeof(double));
  ippt  = (int    *)calloc((npts+1), sizeof(int   ));
  gn    = (double *)calloc(7*nelems, sizeof(double));
  dgn   = (double *)calloc(7*nelems, sizeof(double));
  ff    = (double *)calloc(2*npts, sizeof(double));
  rh    = (double *)calloc(2*npts, sizeof(double));
  if (vn == NULL || arel == NULL || arep == NULL || arepn == NULL ||
      arep3 == NULL || px == NULL || xnrm == NULL || xwt == NULL ||
      ippt == NULL || gn == NULL || dgn == NULL || ff == NULL || rh == NULL) {
    ERRMSG("memory allocation failure");
    return -1;
  }
  printf("[3/6] Computing surface geometry and Green's functions ... ");
  fflush(stdout);
  tic=time();
  ProcessElementGeometry(meshfmt, npts, nelems, node, p, vn, arel, 
			 arep, arepn, arep3, vnp, ippt, px, xnrm, xwt,&S,&V); 
  toc=time();
  t_E=toc-tic;
  tic=time();
  SetGNDGN(p, vn, ncharges, xq, q, node, nelems, gn, dgn); 
  toc=time();
  t_G=toc-tic;
  printf("done (geometry %.3lfs, Green's %.3lfs)\n", t_E, t_G);
  fflush(stdout);
 }else{
  printf("[2/6] Generating surface mesh (automesh) ... ");
  fflush(stdout); 
  double S0=v_area;
  radius(r,ncharges,probe);
  gtmeshg(&S0,xq,r,&ncharges,&npts,&ngauss);
  fprintf(OUT,"----------------------------------------------------------------------\n"
	 "Problem parameters:\n"
	 "%-50s%20d\n"
         "%-50s%20.3lf\n"
         "%-50s%20.3lf\n"
         "%-50s%19.3lfM\n"
         "%-50s%19.3lfK\n"
         "%-50s%9.3lfkcal/mol.A2\n"
         "%-50s%12.3lfkcal/mol\n"
         "%-50s%9.3lfkcal/mol.A3\n"
         "%-50s%20s\n"
         "%-50s%20s\n"
	 "%-50s%20d\n",
	 "... Number of point charges inside the molecule:", ncharges, 
         "... Solute dielectric:", di,
         "... Solvent dielectric:", de,
         "... bulk salt concentration:",concentration/1000,
         "... Temperature:",temperature,
         "... coefficient of surface tension:",gamma,
         "... constants of b",b,
         "... Pressure:", beta,
         "... PQR file:", fpqr,
         "... logfile:",output, 
         "... FMMACCURACY:",FMMACCURACY); 

  fprintf(OUT,"\n----------------------------------------------------------------------\n""Auto mesh:\n");
  fprintf(OUT,"%-50s%20d\n","... Number of elements",npts);
  ippt  = (int    *)calloc((npts+1), sizeof(int   ));
  arep  = (double *)calloc(npts, sizeof(double));
  arepn = (double *)calloc(npts, sizeof(double));
  arep3 = (double *)calloc(3*npts, sizeof(double));
  p     = (double *)calloc(3*npts, sizeof(double));
  vnp   = (double *)calloc(3*npts, sizeof(double));
  px    = (double *)calloc(3*ngauss, sizeof(double));
  xnrm  = (double *)calloc(3*ngauss, sizeof(double));
  xwt   = (double *)calloc(ngauss, sizeof(double));
  gn    = (double *)calloc(npts, sizeof(double));
  dgn   = (double *)calloc(npts, sizeof(double));
  ff    = (double *)calloc(2*npts, sizeof(double));
  rh    = (double *)calloc(2*npts, sizeof(double));
  if (p==NULL||vnp==NULL || arep == NULL || arepn == NULL ||
      arep3 == NULL || px == NULL || xnrm == NULL || xwt == NULL ||
      ippt == NULL || gn == NULL || dgn == NULL || ff == NULL || rh == NULL) {
    ERRMSG("memory allocation failure");
    return -1;
   }
  tic=time();
  meshg(S0,xq,r,&ncharges,p,vnp,arep,arepn,arep3,px,ippt,xnrm,xwt,&S,&V);
  toc=time();
  walltime=toc-tic;
  fprintf(OUT,"%-50s%20.8lf\n","... Time for mesh generation",walltime);
  fprintf(OUT,"%-50s%20.8e\n" "%-50s%20.8e\n","... Area is:",S,"... Volme is :",V);
  printf("%d elements (%.3lfs)\n", npts, walltime);
  printf("[3/6] Computing Green's functions ... ");
  fflush(stdout);
  SetGNDGN0(npts,p,vnp,ncharges,xq,q,gn,dgn);
  printf("done\n");
  fflush(stdout);
  }

  fprintf(OUT,"%-50s%20.8lf\n"
	 "%-50s%19.8lfA\n"
	 "%-50s%20d\n"
	 "----------------------------------------------------------------------\n\n",
	 "... Kappa:", kap, "... Debye screening length:", 1.0/kap, 
	 "... Number of cilk workers:", __cilkrts_get_nworkers());
  
  printf("[4/6] Solving linearized Poisson-Boltzmann equation (GMRES + AFMM) ...");
  fflush(stdout);
  tic=time();
  SolvePoissonBoltzmann(npts, p, vnp, arep, arepn, arep3, ncharges, q, 
			xq, px, ippt, xnrm, xwt, ff, rh,argv[0]); 
  toc=time();
  t_P=toc-tic;
  printf(", total %.3lfs)\n", t_P);
  fflush(stdout);
  
  for (int i = 0; i < 2*npts; i++)
    ff[i] *= unitfactor; 

  // ======================================================================
  // 动态激活反应场模块
  // ======================================================================
  printf("[5/6] Computing reaction field and solvation energy ... ");
  fflush(stdout);
  double elec_re = 0.0;
  if (is_write_re) {
      if (automesh == 0) {
          ComputeReactionFieldAtAtoms_HighPrecision(nelems, node, p, vn, arel, npts, ff, ncharges, xq, phi_re);
      } else {
          ComputeReactionFieldAtAtoms_Nodal(npts, p, vnp, arep, ff, ncharges, xq, phi_re);
      }
      
      FILE *f_re = fopen(freacf, "w");
      if (f_re) {
          fprintf(f_re, "%% Atom_Index X Y Z Phi_RE\n");
          for (int i = 0; i < ncharges; i++) {
              fprintf(f_re, "%d %.6f %.6f %.6f %.6e\n", i + 1, xq[3*i], xq[3*i+1], xq[3*i+2], phi_re[i]);
          }
          fclose(f_re);

      } else {
          fprintf(OUT, "Warning: Could not open %s for writing.\n", freacf);
      }

      for (int i = 0; i < ncharges; i++) {
          elec_re += 0.5 * q[i] * phi_re[i];
      }
  }
  // ======================================================================


  tic=time();
  if(isurfp==1)
   WritePotential(automesh,surfp, npts, nelems,node,p, vnp, ff); 
  toc=time();
  t_W=toc-tic;
  
  double elec=0.0;
  if(automesh==0){
   elec=ComputeSolvationEnergy(nelems, gn, dgn, ff, npts, arel, node);
  } else { 
   for(int i=0;i<npts;i++) elec +=(gn[i]*ff[i+npts]*dei-dgn[i]*ff[i])*arep[i]/2.0;
   elec /=4*3.14159265358/0.985; 
  }
  
  double energy=elec+gamma*S+b+beta*V;
  printf("done (polar: %.6f kcal/mol, total: %.6f kcal/mol)\n", elec, energy);
  printf("[6/6] Writing output files ...\n");
  if (is_write_re) printf("      Reaction field:    %s\n", freacf);
  if (isurfp == 1) printf("      Surface potential: %s\n", surfp);
  printf("      Log file:          %s\n", output);
  fflush(stdout);
  
  fprintf(OUT,"%-50s%20.5e\n"
	 "%-50s%20.5e\n",
	 "... Total Solvation energy:", energy,
         "... polar part:", elec);
     //"... polar part (Surface Integral):", elec);
     
  //if (is_write_re) {
  //    fprintf(OUT, "%-50s%20.5e\n", "... polar part (Reaction Field):", elec_re);
  //}

  fprintf(OUT, "%-50s%20.5e\n"
	 "----------------------------------------------------------------------\n", 
     "... nopolar part:", energy-elec 
	 );

  t1 =time();
  printf("Completed in %.3lfs.\n", t1 - t0);
  fprintf(OUT,"\n\n----------------------------------------------------------------------\n");
  fprintf(OUT,"AFMPB functions performance:\n");
   if(automesh!=1){
   fprintf(OUT,"%-50s%19.3lfs\n","... Time for ReadPQRFile",t_R);
   fprintf(OUT,"%-50s%19.3lfs\n","... Time for ReadMeshFile",t_M);
   fprintf(OUT,"%-50s%19.3lfs\n","... Time for ProcessElementGeometry",t_E);
   fprintf(OUT,"%-50s%19.3lfs\n","... Time for SetGNDGN",t_G);
   }
   fprintf(OUT,"%-50s%19.3lfs\n","... Time for SetRightHandSide",t_H);
   fprintf(OUT,"%-50s%19.3lfs\n","... Time for BuildGraph",t_B);
   fprintf(OUT,"%-50s%19.3lfs\n","... Time for SetSelfMatrix",t_Z);
   fprintf(OUT,"%-50s%19.3lfs\n","... Total matrix-vector multiply time:",t_Q);
   if(isurfp==1)
   fprintf(OUT,"%-50s%19.3lfs\n","... Time for WritePotential",t_W);
   fprintf(OUT,"%-50s%19.3lfs\n","... Total time",t1-t0);
   fprintf(OUT,"%-50s%18.3lfMB\n","... Total memory used:",mem0);
   
   if(automesh==0) {free(vn); free(arel);} 
   free(xq); free(q); free(r);
   free(arep); free(arepn); free(arep3);
   free(px); free(xnrm); free(xwt); free(ippt);
   free(gn); free(dgn); free(ff); free(rh);
   free(phi_re); 
   
   fclose(OUT);
  return 0;
}
