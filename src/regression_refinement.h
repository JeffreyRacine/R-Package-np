#ifndef NP_REGRESSION_REFINEMENT_H
#define NP_REGRESSION_REFINEMENT_H
#include <R_ext/Lapack.h>
#include <R_ext/BLAS.h>
/* Local test in the existing zero-penalty correction only. */
#include <float.h>
static inline NPContrastNumber np_lp_normal_root(double w,double M,double x,double b){
  double err=fma(-b,b,x)+fma(-x,M,w)/M;
  return np_contrast_two_sum(b,err/(2.*b));
}
static inline NPContrastNumber np_lp_weight_root(double w,double M,double b){
  if(w==M)return np_contrast_number(1.);
  double x=w/M;
  if(w>=DBL_MIN/DBL_EPSILON && x>=DBL_MIN/DBL_EPSILON)
    return np_lp_normal_root(w,M,x,b);
  int i,j;
  double l=frexp(w,&i),h=frexp(M,&j);
  int k=i-j;
  if(k%2){l*=2.;--k;}
  x=l/h;
  NPContrastNumber v=np_lp_normal_root(l,h,x,sqrt(x));
  v.hi=scalbn(v.hi,k/2);v.lo=scalbn(v.lo,k/2);
  return v;
}
static inline NPContrastNumber np_lp_scaled_product(NPContrastNumber d,NPContrastNumber x,double norm){
  if(x.hi==0. && x.lo==0.)return np_contrast_number(0.);
  double h=d.hi*x.hi;
  if(fabs(h)<DBL_MIN/DBL_EPSILON){
    /* A simultaneous binary shift preserves the quotient. If the ratio
       itself is tiny, scale the product operands separately. */
    int xe,de,se;
    double xh=frexp(x.hi,&xe),dh=frexp(d.hi,&de),s=frexp(norm,&se);
    double a=xh*dh;
    double lo=fma(xh,dh,-a)+dh*scalbn(x.lo,-xe)+xh*scalbn(d.lo,-de);
    double q=a/s, e=(fma(-q,s,a)+lo)/s;
    NPContrastNumber z={scalbn(q,xe+de-se),scalbn(e,xe+de-se)};
    return z;
  }
  double l=fma(d.hi,x.hi,-h)+(d.lo*x.hi+d.hi*x.lo);
  double q=h/norm;
  NPContrastNumber z={q,(fma(-q,norm,h)+l)/norm};
  return z;
}
static inline void np_lp_accumulate_product(NPContrastNumber *s,NPContrastNumber z,double v){
  NPContrastNumber term=np_contrast_two_product(z.hi,v);
  term.lo+=z.lo*v;
  np_contrast_accumulate(s,term);
}

static inline int np_lp_refine_action_impl(int pending,int grouped,NPRegressionPrecision *q,double *const *X,const double *target,
                  double *work,NPContrastNumber *acc){
 const int m=q->m,p=q->p,one=1;
 if(m!=q->n||q->active_count||q->root_ridge||q->fast_affine||q->cubic_scale)return 0;
 double *a=work+m,*r=work,*delta=work+m+p;
 for(int j=0;j<p;j++){
   int k=q->pivot[j]-1;
   NPContrastNumber c=np_contrast_number(target[k]);
   if(q->affine_origin && k)c=np_contrast_subtract(c,np_contrast_two_product(target[0],q->affine_origin[k]));
   acc[j]=np_contrast_divide(c,np_contrast_number(q->scale[k]));
   a[j]=np_contrast_value(acc[j]);
 }
 F77_CALL(dtrsv)("U","T","N",&p,q->a,&m,a,&one FCONE FCONE FCONE);
 F77_CALL(dtrsv)("U","N","N",&p,q->a,&m,a,&one FCONE FCONE FCONE);
 const double M=q->max_weight;
 int in_span=!grouped && !q->affine_origin && m>=p && M>0x1p-100 && M<0x1p100;
 for(int j=0;j<p && in_span;j++){
   int k=q->pivot[j]-1;
   if(!(q->scale[k]>0x1p-100 && q->scale[k]<0x1p100 &&
        fabs(a[j])<0x1p100 && fabs(target[k])<0x1p100))in_span=0;
 }
 if(in_span){
   /* The initial action is a represented weighted polynomial. Only its
    * constraint residual needs a correction in the column space. */
   for(int j=0;j<p;j++){
     int k=q->pivot[j]-1;
     double norm=q->scale[k];
     double v=a[j]/norm;
     q->row[j]=fma(-v,norm,a[j])/norm;
     a[j]=v;
     acc[j]=np_contrast_two_product(target[k],M);
   }
   /* Each contiguous strip retains pivot order within a donor, followed
    * by physical donor order within a constraint. Skip all structural
    * zeros before forming products even on an incomplete last strip. */
   enum { NP_SPAN_ROWS = 32 };
   NPContrastNumber lanes[NP_SPAN_ROWS];
   for(int i=0;i<m;){
     if(q->weights[i]==0.){r[i++]=0.;continue;}
     int len=0;
     while(len<NP_SPAN_ROWS && len<m-i && q->weights[i+len]!=0.){
       if(!(q->sw[i+len]>0.))return 0;
       ++len;
     }
     memset(lanes,0,(size_t)len*sizeof(*lanes));
     for(int j=0;j<p;j++){
       const NPContrastNumber coef={a[j],q->row[j]};
       const double *col=X[q->pivot[j]-1]+i;
       for(int k=0;k<len;k++)
         np_lp_accumulate_product(lanes+k,coef,col[k]);
     }
     for(int k=0;k<len;k++){
       lanes[k]=np_contrast_scale(lanes[k],q->weights[i+k]);
       r[i+k]=np_contrast_value(lanes[k])/M;
     }
     for(int j=0;j<p;j++){
       const double *col=X[q->pivot[j]-1]+i;
       NPContrastNumber column=acc[j];
       for(int k=0;k<len;k++)
         np_lp_accumulate_product(&column,lanes[k],-col[k]);
       acc[j]=column;
     }
     i+=len;
   }
   for(int j=0;j<p;j++){
     int k=q->pivot[j]-1;
     delta[j]=(np_contrast_value(acc[j])/M)/q->scale[k];
   }
   F77_CALL(dtrsv)("U","T","N",&p,q->a,&m,delta,&one FCONE FCONE FCONE);
   memcpy(q->row,r,(size_t)m*sizeof(double));
   memcpy(r,delta,(size_t)p*sizeof(double));
   memset(r+p,0,(size_t)(m-p)*sizeof(double));
   int info=0;
   F77_CALL(dormqr)("L","N",&m,&one,&p,q->a,&m,q->tau,r,&m,q->work,&q->work_capacity,&info FCONE FCONE);
   if(info)return 0;
   for(int i=0;i<m;i++){
     q->row[i]+=q->sw[i]*r[i];
     if(!isfinite(q->row[i]))return 0;
   }
   return 1;
 }
 if(pending && !np_regression_precision_row(q,target))return 0;
 for(int i=0;i<m;i++){
   NPContrastNumber t=np_contrast_number(-q->u[i]);
   if(q->weights[i]>0.0){
     const double b=q->sw[i];
     if(!(b>0.0))return 0;
     if(grouped){
      const NPContrastNumber mass = np_contrast_divide(
          np_contrast_number(q->weights[i]), np_contrast_number(q->max_weight));
      const NPContrastNumber root = np_contrast_add(
          np_contrast_number(b),
          np_contrast_divide(np_contrast_subtract(mass, np_contrast_two_product(b, b)),
                             np_contrast_number(2 * b)));
      for (int j = 0; j < p; j++) {
        int k = q->pivot[j] - 1;
        NPContrastNumber v = np_contrast_number(X[k][i]);
        if (q->affine_origin && k)
          v = np_contrast_subtract(v, np_contrast_number(q->affine_origin[k]));
        const NPContrastNumber row = np_contrast_divide(
            np_contrast_multiply(root, v), np_contrast_number(q->scale[k]));
        t = np_contrast_add(t, np_contrast_scale(row, a[j]));
        acc[j] = np_contrast_subtract(acc[j], np_contrast_scale(row, q->u[i]));
      }
     } else {
     const NPContrastNumber root=np_lp_weight_root(q->weights[i],q->max_weight,b);
     for(int j=0;j<p;j++){
       int k=q->pivot[j]-1;
       NPContrastNumber v=np_contrast_number(X[k][i]);
       if(q->affine_origin && k)v=np_contrast_two_sum(v.hi,-q->affine_origin[k]);
       const NPContrastNumber row=np_lp_scaled_product(root,v,q->scale[k]);
       np_lp_accumulate_product(&t,row,a[j]);
       np_lp_accumulate_product(acc+j,row,-q->u[i]);
     }
     }
   }
   r[i]=np_contrast_value(t);
   if(!isfinite(r[i]))return 0;
 }
 for(int j=0;j<p;j++)delta[j]=np_contrast_value(acc[j]);
 F77_CALL(dtrsv)("U","T","N",&p,q->a,&m,delta,&one FCONE FCONE FCONE);
 int info=0;
 F77_CALL(dormqr)("L","T",&m,&one,&p,q->a,&m,q->tau,r,&m,q->work,&q->work_capacity,&info FCONE FCONE);
 if(info)return 0;
 memcpy(r,delta,p*sizeof(*r));
 F77_CALL(dormqr)("L","N",&m,&one,&p,q->a,&m,q->tau,r,&m,q->work,&q->work_capacity,&info FCONE FCONE);
 if(info)return 0;
 for(int i=0;i<m;i++){
    q->row[i]=q->sw[i]*(q->u[i]+r[i]);
    if(!isfinite(q->row[i])) return 0;
 }
 return 1;
}
static inline int np_lp_refine_action(int grouped,NPRegressionPrecision *q,
    double *const *X,const double *target,double *work,NPContrastNumber *acc){
  return np_lp_refine_action_impl(0,grouped,q,X,target,work,acc);
}
static int np_lp_refine_fit_action(NPRegressionPrecision *q,double *const *X,const double *target,
                  double *work,NPContrastNumber *acc){
  return np_lp_refine_action(0,q,X,target,work,acc);
}
static double np_lp_refinement_risk(NPRegressionPrecision *q) {
  if(q->root_ridge || q->fast_affine || q->ordinary_basis || q->active_count) return 0.;
  return np_action_relative_risk(q);
}

/* D is diagonal and max(D) == 1. Transfer the error estimate on u
 * to D u. The comparison retains all previous referrals. */
static int np_lp_direction_needs_refinement(const NPRegressionPrecision *q,double risk) {
  if(risk==0.)return 0;
  if(!(risk<1.) || q->m!=q->n)return 1;
  const int one=1;
  double u=F77_CALL(dnrm2)(&q->n,q->u,&one);
  double row=F77_CALL(dnrm2)(&q->n,q->row,&one);
  if(!isfinite(u)||!isfinite(row))return 1;
  if(u==0.)return row!=0.;
  return !(row>0. && risk<row/u);
}
#endif
