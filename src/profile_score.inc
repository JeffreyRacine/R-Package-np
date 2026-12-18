/* Conditional and unconditional LC scores on exact continuous sites.
 * Neither selection nor any active tree is modified. Prepared callers
 * keep their own owners. All work is scoped to one physical candidate. */
#include "profile_score.h"
extern double **matrix_XY_continuous_train_extern;

static int np_site_row(int g, int op, int p, double **x, double **eval,
                          double **bw, double *scale, int norm, int weights, double *sum, double *out)
{
  int codes[32] = {0}, ops[32];
  for(int l=0;l<p;l++) ops[l]=op;
  return kernel_weighted_sum_np_ctx(codes,NULL,NULL,BW_FIXED,g,1,0,0,p,
    0,0,1,norm,weights,0,0,0,0,ops,OP_NOOP,0,0,NULL,1,0,0,NP_TREE_FALSE,
    0,NULL,NULL,NULL,NULL,NULL,NULL,x,NULL,NULL,eval,NULL,NULL,NULL,
    scale,1,bw,bw,NULL,NULL,NULL,NULL,sum,NULL,out,NULL,NULL);
}

static int np_site_kernel(int g, int op, int p, double **x, double **eval,
                          double **bw, double *scale, double *out)
{
  double sum=0.0;
  return np_site_row(g,op,p,x,eval,bw,scale,1,1,&sum,out);
}

/* The LC conditional criterion goes through the LP engine. Cache its
 * integrated Y columns, never a raw dot product with an ad hoc diagonal
 * correction. The X deletion, normalization and block sums stay intact. */
static int np_site_conditional_cdf(int n, int nt, int ny, double **grid,
    int k, const int *idx, const int *tid, double *scale, double *cv)
{
#ifdef MPI2
  const int parallel=np_objective_outer_rows_enabled(1);
  const int ranks=parallel ? iNum_Processors : 1, rank=parallel ? my_rank : 0;
  const int b=MIN(np_conditional_lp_cvls_block_size_with_fixed(n,5U,1U,1U),n);
#else
  const int ranks=1, rank=0;
  const int b=MIN(np_conditional_lp_cvls_block_size(n,5U,1U),n);
#endif
  /* A complete search on the multi-block LP path moved predictions
   * despite matching fixed scores. Keep its incumbent computation. */
  if(b!=n || k>b || !np_conditional_lp_stream_engine_supported()) return 0;
  const int blocks=1+(n-1)/b;
  const size_t cells=(size_t)(b+k)*n+(size_t)k*(b+ny)+blocks;
  if(cells>2097152u) return 0;
  double *data=(double *)R_alloc(cells,sizeof(double));
  double **x=(double **)R_alloc(b+k,sizeof(double *)), **y=x+b;
  for(int i=0;i<b+k;i++) x[i]=data+(size_t)i*n;
  double *fit=data+(size_t)(b+k)*n,*terms=fit+(size_t)k*b;
  double *points[32];
  for(int l=0;l<ny;l++){
    points[l]=terms+blocks+(size_t)l*k;
    for(int t=0;t<k;t++) points[l][t]=grid[l][idx[t]-1];
  }
  memset(terms,0,blocks*sizeof(*terms));
  int failed=0;
  if(rank<blocks)
    failed=np_conditional_y_eval_block_stream_op_core(scale,0,k,OP_INTEGRAL,
      NULL,NULL,points,k,
#ifdef MPI2
      parallel,
#endif
      y);
  for(int r=rank;r<blocks && !failed;r+=ranks){
    const int base=r*b, ib=MIN(b,n-base);
#ifdef MPI2
    failed=np_conditional_x_weight_block_stream_core_suppress(scale,base,ib,parallel,x);
#else
    failed=np_conditional_x_weight_block_stream_core(scale,base,ib,x);
#endif
    if(failed) break;
    np_blas_dgemm_tn_int(ib,k,n,x[0],y[0],fit);
    double sum=0.0;
    for(int j0=0;j0<nt;j0+=b){
      const int last=MIN(nt,j0+b);
      for(int i=0;i<ib;i++){
        for(int j=j0;j<last;j++){
          if(cdfontrain_extern && base+i==j) continue;
          const double v=np_conditional_indicator_original_order(base+i,j)-
                         fit[(size_t)(tid[j]-1)*ib+i];
          sum+=v*v;
        }
      }
    }
    terms[r]=sum;
  }
#ifdef MPI2
  failed=np_conditional_outer_buffer_finish(parallel,blocks,failed,terms,NULL,
                                            "profile conditional CDF blocks");
#endif
  np_glp_cv_clear_extern();
  if(failed){
    if(np_conditional_failure_pending()){ *cv=DBL_MAX; return 1; }
    error("profile conditional CDF kernel failed");
  }
  double total=0.0;
  for(int r=0;r<blocks;r++) total+=terms[r];
  if(np_distribution_cvls_finalize(total,n,nt,cdfontrain_extern,cv)!=
     NP_DISTRIBUTION_CVLS_FINALIZE_OK) error("invalid conditional CDF loss");
  return 1;
}

extern double dbl_memfac_dls_extern;

/* A near-flat CDF minimum can distinguish two otherwise equivalent
 * reductions. Reuse kernel evaluations, keeping the original donor and
 * loss order, self index, threshold multiplicity and block partition.
 * No cache crosses a bandwidth or a call. */
static int np_site_distribution(int n, int nt, int nx, int ny, int empirical,
    double **orig, double **grid,
    double **bw, double *scale, double *cv)
{
  const int conditional=nx!=0;
  if(int_TREE_X || (conditional && (int_TREE_XY || int_TREE_Y)) ||
     !grid || nt>2000000) return 0;
  size_t capacity=0, full=0;
  /* Preserve the incumbent distributed reduction until we have a
   * stable collective CDF replay at very flat minima. */
#ifdef MPI2
  if(!conditional && np_objective_outer_rows_enabled(1)) return 0;
#endif
  if(!conditional &&
     (np_jksum_memfac_cells(dbl_memfac_dls_extern,&capacity)!=NP_JKSUM_BLOCK_PLAN_OK ||
      !np_jksum_distribution_one_full_plan_safe(n,nt,capacity,INT_MAX,&full)))
    return 0;
  const size_t row=(size_t)n+1;
  const size_t limit=conditional ? 2097152u : MIN(capacity,2097152u);
  const int cap=(int)MIN((size_t)nt,limit/row);
  if(cap<1) return 0;
  size_t slots=1;
  while(slots<(size_t)cap*2) slots*=2;
  int *table=(int *)R_alloc(slots+2*cap+nt,sizeof(int));
  memset(table,0,slots*sizeof(int));
  int *idx=table+slots,*freq=idx+cap,*tid=freq+cap;
  np_profile_column cols[32]={{0}};
  for(int l=0;l<ny;l++) {
    if(!grid[l]) return 0;
    cols[l].real=grid[l];
  }
  const int k=np_exact_scan(cols,nt,ny,cap,slots,table,idx,freq,tid,0);
  if(k<1 || k>nt/2) return 0;

  if(conditional) return np_site_conditional_cdf(n,nt,ny,grid,k,idx,tid,scale,cv);

  /* Reuse only the integral. Each row still enters the loss in order. */
  double *Y=(double *)R_alloc(row*k,sizeof(double)), *q[32];
  memset(Y,0,row*k*sizeof(double));
  int failed=0;
  memset(freq,0,k*sizeof(int));
  double total=0.0;
  for(int j=0;j<nt;j++){
#ifndef MPI2
    if((j&63)==0) R_CheckUserInterrupt();
#endif
    const int t=tid[j]-1;
    double *K=Y+(size_t)t*row;
    if(!freq[t]){
      for(int l=0;l<ny;l++) q[l]=grid[l]+j;
      if(np_site_row(n,OP_INTEGRAL,ny,orig,q,bw,scale,1,0,K+n,K)){
        failed=1;break;
      }
      freq[t]=1;
    }
    if(empirical && np_mseries_accelerate_enabled_cache && ny<=3){
#if NP_ACCEL_GAUSS_COMPILED
      if(ny>=2)
        total=np_distribution_cvls_continuous_q123_neon(ny,BW_FIXED,j,0,
          0,n-1,1,n,orig,grid,K[n],n-1.,K,total);
      else
#endif
        total=np_distribution_cvls_continuous_q123(ny,BW_FIXED,j,0,
          0,n-1,1,n,orig,grid,K[n],n-1.,K,total);
    }else{
      total=np_distribution_cvls_accumulate_row(j,0,n-1,empirical,0,ny,
        NULL,orig,NULL,grid,K[n],n-1.,K,1,total);
    }
  }
  if(failed || np_distribution_cvls_finalize(total,n,nt,empirical,cv)!=
     NP_DISTRIBUTION_CVLS_FINALIZE_OK) error("profile CDF calculation failed");
  return 1;
}

static int np_site_density_point(double *scale, int conditional, int kind, double *cv)
{
  const int n=num_obs_train_extern;
  const int nx=conditional ? num_reg_continuous_extern : 0;
  const int ny=conditional ? num_var_continuous_extern : num_reg_continuous_extern;
  const int p=nx+ny, cdf=kind==NP_SITE_CDF;
  const int nt=cdf ? num_obs_eval_extern : 0;
  const int empirical=cdf && cdfontrain_extern;
  if(n<128 || n>2000000 || p>32 || ny<1 || (conditional && nx<1) ||
     KERNEL_den_extern!=CK_GAUSS2 || BANDWIDTH_den_extern!=BW_FIXED ||
     num_reg_ordered_extern || num_reg_unordered_extern ||
     (cdf && (nt<1 || (empirical && nt!=n)))) return 0;
  if(conditional){
    if(np_lp_engine_extern!=NP_LP_ENGINE_SCALAR || KERNEL_reg_extern!=CK_GAUSS2 ||
       num_var_ordered_extern || num_var_unordered_extern ||
       int_cxker_bound_extern || int_cyker_bound_extern ||
       ((int_TREE_X || int_TREE_Y) && !int_TREE_XY)) return 0;
  } else if(int_cker_bound_extern) return 0;
  double **y=conditional ? matrix_Y_continuous_train_extern : matrix_X_continuous_train_extern;
  double **grid=conditional ? matrix_Y_continuous_eval_extern : matrix_X_continuous_eval_extern;
  if(!y || (cdf && !empirical && !grid)) return 0;
  /* Never zip marginal tree permutations. The joint training array
   * retains the original pairs in its own permutation. */
  const int joint=conditional && int_TREE_XY;
  if(joint && !matrix_XY_continuous_train_extern) return 0;
  double *orig[32],*bw[32],width[32],*sites[32],*query[32];
  np_profile_column cols[32]={{0}};
  int kernel[32]={0};
  for(int l=0;l<p;l++){
    orig[l]=joint ? matrix_XY_continuous_train_extern[l] : l<nx ? matrix_X_continuous_train_extern[l] : y[l-nx];
    if(!orig[l]) return 0;
    cols[l].real=orig[l];
    bw[l]=&width[l];
  }
  if(kernel_bandwidth_mean(CK_GAUSS2,BW_FIXED,n,n,0,0,0,p,0,0,1,
       scale,NULL,NULL,orig,orig,NULL,bw,NULL)) return 0;
  /* Keep all potentially prunable and unknown routes with the
   * incumbent, including the response-side integral or convolution. */
  if(int_TREE_X && np_fixed_tree_capability_from_common_root(BW_FIXED,
      conditional ? nx : p,kdt_extern_X,kernel,NULL,NULL,bw)!=NP_TREE_CANNOT_PRUNE) return 0;
  if(joint && np_fixed_tree_capability_from_common_root(BW_FIXED,p,
      kdt_extern_XY,kernel,NULL,NULL,bw)!=NP_TREE_CANNOT_PRUNE) return 0;
  if(conditional && int_TREE_Y && np_fixed_tree_capability_from_common_root(BW_FIXED,ny,
      kdt_extern_Y,kernel,NULL,NULL,bw+nx)!=NP_TREE_CANNOT_PRUNE) return 0;
  if(kind!=NP_SITE_ML){
    for(int l=nx;l<p;l++) kernel[l]=CK_GAUSS2+OP_CFUN_OFFSETS[cdf ? OP_INTEGRAL : OP_CONVOLUTION];
    const KDT *tree=conditional ? kdt_extern_Y : kdt_extern_X;
    if((conditional ? int_TREE_Y : int_TREE_X) &&
       np_fixed_tree_capability_from_common_root(BW_FIXED,ny,tree,
         kernel+nx,NULL,NULL,bw+nx)!=NP_TREE_CANNOT_PRUNE) return 0;
    if(joint && np_fixed_tree_capability_from_common_root(BW_FIXED,p,kdt_extern_XY,
       kernel,NULL,NULL,bw)!=NP_TREE_CANNOT_PRUNE) return 0;
  }
  const int cap=n/4;
  size_t slots=1;
  while(slots<2*(size_t)cap) slots*=2;
  int *table=(int *)R_alloc(slots+n+2*cap,sizeof(int));
  memset(table,0,slots*sizeof(int));
  int *first=table+slots,*count=first+cap,*id=count+cap;
  const int g=np_exact_scan(cols,n,p,cap,slots,table,first,count,id,0);
  if(g<2) return 0;
  const size_t workspace=(size_t)(p+4)*g;
  if(workspace>2097152u) return 0;
  np_refresh_runtime_tolerances();
  double *data=(double *)R_alloc(workspace,sizeof(double));
  double *w=data+(size_t)p*g, *normal=w+g, *conv=normal+g;
  double *loss=conv+g;
  int singleton=0;
  for(int h=0;h<g;h++) if(count[h]==1) singleton=1;
  const double utol=np_largeh_enabled() ?
    np_cont_largeh_utol(CK_GAUSS2,np_cont_largeh_rel_tol()) : 0.0;
  double logmin=0, logmax=0;
  for(int l=0;l<p;l++){
    sites[l]=data+(size_t)l*g;
    double lo=DBL_MAX, hi=-DBL_MAX;
    for(int h=0;h<g;h++){
      double v=orig[l][first[h]-1];
      sites[l][h]=v;
      lo=fmin(lo,v);hi=fmax(hi,v);
    }
    if(!(width[l]>0) || !R_FINITE(width[l])) return 0;
    double ratio=(hi-lo)/width[l];
    if(!(ratio>0) || !R_FINITE(ratio) || (utol>0 && width[l]>=(hi-lo)/utol)) return 0;
    logmax+=fabs(log(width[l]))+1;
    logmin+=ratio*ratio;
  }
  /* Original support, zero-density guards, and large-scale shortcuts
   * retain precedence whenever a positive ordinary row is uncertain. */
  if(logmax>0.25*log(DBL_MAX) || (singleton && logmin>0.5*log(DBL_MAX))) return 0;
  if(cdf) return np_site_distribution(n,nt,nx,ny,empirical,orig,grid,bw,scale,cv);
  int start=0,num=g,failed=0;
  memset(loss,0,g*sizeof(*loss));
#ifdef MPI2
  const int parallel=np_objective_outer_rows_enabled(1);
  np_objective_outer_owned_rows(0,g,parallel,&start,&num);
#endif
  for(int i=start;i<start+num;i++){
#ifndef MPI2
    if((i&63)==0) R_CheckUserInterrupt();
#endif
    for(int l=0;l<p;l++) query[l]=sites[l]+i;
    if(conditional && np_site_kernel(g,OP_NORMAL,nx,sites,query,bw,scale,w)){
      failed=1;break;
    }
    double mass=0.0,cm=0.0;
    for(int h=0;h<g;h++){
      w[h]=(conditional ? w[h] : 1.0)*(count[h]-(i==h));
      np_profile_lc_add(w[h],&mass,&cm);
    }
    if(!(mass>0) || !R_FINITE(mass)){failed=1;break;}
    for(int h=0;h<g;h++) w[h]/=mass;
    if(np_site_kernel(g,OP_NORMAL,ny,sites+nx,query+nx,bw+nx,scale+nx,normal)){
      failed=1;break;
    }
    double density=0,cd=0;
    for(int h=0;h<g;h++) np_profile_lc_add(w[h]*normal[h],&density,&cd);
    if(!(density>0) || !R_FINITE(density)){failed=1;break;}
    if(kind==NP_SITE_ML){
      loss[i]=count[i]*np_guarded_cvml_contribution(density);
    }else{
      double square=0,cs=0;
      if(np_site_kernel(g,OP_CONVOLUTION,ny,sites,query,bw,scale,conv)){
        failed=1;break;
      }
      for(int h=0;h<g;h++) np_profile_lc_add(count[h]*conv[h]/n,&square,&cs);
      loss[i]=(double)count[i]/n*(square-2*density);
    }
    if(!R_FINITE(loss[i])){failed=1;break;}
  }
#ifdef MPI2
  failed=np_objective_outer_buffer_finish(parallel,g,failed,loss,NULL,"grouped density score");
#endif
  if(failed) error("grouped density calculation failed");
  double total=0.0,c=0.0;
  for(int i=0;i<g;i++) np_profile_lc_add(loss[i],&total,&c);
  if(!R_FINITE(total)) error("nonfinite grouped density score");
  *cv=total;
  return 1;
}

attribute_hidden int np_profile_score_try(double *scale, int conditional, int kind, double *cv)
{
  void *mark=vmaxget();
  const int used=np_site_density_point(scale,conditional,kind,cv);
  vmaxset(mark);
  return used;
}
