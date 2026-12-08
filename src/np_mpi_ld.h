#ifndef NP_MPI_LD_H
#define NP_MPI_LD_H
#include <mpi.h>
#include <float.h>
#include <string.h>
#ifndef NP_LD_REPORT
#include <R_ext/Print.h>
#include <R_ext/Error.h>
#define NP_LD_REPORT REprintf
#define NP_LD_ERROR Rf_error
#endif

/* MS-MPI describes the Microsoft C ABI. Rtools uses the GNU x64 ABI.
 * Keep the native numeric datatype and predefined operation on Unix. */
#if defined(_WIN64) && defined(__MINGW32__) && defined(MSMPI_VER)
#define NP_MPI_LD_CHECK_ABI 1
#endif

typedef struct {
  MPI_Datatype type;
  MPI_Op op;
  int owned;
} np_ld_transfer;

static void np_ld_report_error(int rc, const char *site)
{
  char message[MPI_MAX_ERROR_STRING];
  int length=0;
  if(MPI_Error_string(rc,message,&length)==MPI_SUCCESS &&
     length>0 && length<=MPI_MAX_ERROR_STRING)
    NP_LD_REPORT("npRmpi: %s: MPI error %d (%.*s)\n",site,rc,length,message);
  else
    NP_LD_REPORT("npRmpi: %s: MPI error %d\n",site,rc);
}

/* A collective error can be observed on one rank while its peers are still
 * inside MPI. Do not try another collective or return a partial fit.
 * Local setup and release errors are handled collectively on a usable comm. */
static void np_ld_mpi_check(int rc, MPI_Comm comm, const char *site)
{
  if(rc == MPI_SUCCESS) return;
  np_ld_report_error(rc,site);
  MPI_Abort(comm, rc);
  NP_LD_ERROR("npRmpi: MPI_Abort returned after %s failed (MPI error %d)",site,rc);
}

#ifdef NP_MPI_LD_CHECK_ABI
#ifdef MPIAPI
#define NP_LD_CALL MPIAPI
#else
#define NP_LD_CALL
#endif
/* MPI need not give a buffer of a byte-based datatype C numeric alignment. */
static void np_ld_combine(void *in, void *inout, int n, int maximum)
{
  unsigned char *src = in, *dst = inout;
  for(int i=0; i<n; ++i, src += sizeof(long double), dst += sizeof(long double)) {
    long double a,b;
    memcpy(&a, src, sizeof(a));
    memcpy(&b, dst, sizeof(b));
    b = maximum ? (a > b ? a : b) : a + b;
    memcpy(dst, &b, sizeof(b));
  }
}
static void NP_LD_CALL np_ld_sum(void *a, void *b, int *n, MPI_Datatype *type)
{
  (void)type; np_ld_combine(a,b,*n,0);
}
static void NP_LD_CALL np_ld_max(void *a, void *b, int *n, MPI_Datatype *type)
{
  (void)type; np_ld_combine(a,b,*n,1);
}
#endif

static int np_ld_close(np_ld_transfer *x, MPI_Comm comm)
{
#ifdef NP_MPI_LD_CHECK_ABI
  if(x->owned) {
    int failed=0;
    if(x->op != MPI_OP_NULL) {
      int rc=MPI_Op_free(&x->op);
      if(rc!=MPI_SUCCESS) {
        np_ld_report_error(rc,"long-double operation release");
        failed=1;
      }
    }
    if(x->type != MPI_DATATYPE_NULL) {
      int rc=MPI_Type_free(&x->type);
      if(rc!=MPI_SUCCESS) {
        np_ld_report_error(rc,"long-double datatype release");
        failed=1;
      }
    }
    np_ld_mpi_check(MPI_Allreduce(MPI_IN_PLACE,&failed,1,MPI_INT,MPI_MAX,comm),
                    comm,"long-double release agreement");
    return !failed;
  }
#else
  (void)x; (void)comm;
#endif
  return 1;
}

static int np_ld_open(np_ld_transfer *x, MPI_Op op, MPI_Comm comm)
{
  x->type=MPI_LONG_DOUBLE; x->op=op; x->owned=0;
#ifdef NP_MPI_LD_CHECK_ABI
  int bytes=0, route=4;
  MPI_Aint lb,ext;
  if(MPI_Type_size(MPI_LONG_DOUBLE,&bytes)==MPI_SUCCESS &&
     MPI_Type_get_extent(MPI_LONG_DOUBLE,&lb,&ext)==MPI_SUCCESS && lb==0) {
    if(bytes==8 && ext==8 && sizeof(long double)==8 && LDBL_MANT_DIG==53 &&
       LDBL_MAX_EXP==1024 && FLT_RADIX==2) route=1;
    if(bytes==8 && ext==8 && sizeof(long double)==16 && LDBL_MANT_DIG==64 &&
       LDBL_MAX_EXP==16384 && FLT_RADIX==2) route=2;
  }
  np_ld_mpi_check(MPI_Allreduce(MPI_IN_PLACE,&route,1,MPI_INT,MPI_BOR,comm),
                  comm,"long-double representation agreement");
  if(route==1) return 1;
  if(route!=2) {
    NP_LD_REPORT("npRmpi: unsupported or mixed MPI long-double representation\n");
    return 0;
  }
  x->owned=1; x->type=MPI_DATATYPE_NULL; x->op=MPI_OP_NULL;
  MPI_Datatype datatype;
  int rc=MPI_Type_contiguous((int)sizeof(long double),MPI_BYTE,&datatype);
  if(rc==MPI_SUCCESS) {
    x->type=datatype;
    rc=MPI_Type_commit(&x->type);
  }
  if(rc==MPI_SUCCESS) rc=MPI_Type_get_extent(x->type,&lb,&ext);
  int failed=rc!=MPI_SUCCESS || lb!=0 || ext!=(MPI_Aint)sizeof(long double);
  if(!failed && op!=MPI_OP_NULL) {
    MPI_Op created;
    rc=MPI_Op_create(op==MPI_MAX ? np_ld_max : np_ld_sum,1,&created);
    if(rc==MPI_SUCCESS) x->op=created; else failed=1;
  }
  np_ld_mpi_check(MPI_Allreduce(MPI_IN_PLACE,&failed,1,MPI_INT,MPI_MAX,comm),
                  comm,"long-double setup agreement");
  if(failed) {
    if(rc!=MPI_SUCCESS) np_ld_report_error(rc,"long-double setup");
    NP_LD_REPORT("npRmpi: could not prepare long-double collective on all ranks\n");
    (void)np_ld_close(x,comm);
    return 0;
  }
#else
  (void)comm;
#endif
  return 1;
}

static int np_ld_reduce(long double *v, int n, MPI_Op op, MPI_Comm comm,
                        const char *site)
{
  np_ld_transfer x;
  if(!np_ld_open(&x,op,comm)) return 0;
  np_ld_mpi_check(MPI_Allreduce(MPI_IN_PLACE,v,n,x.type,x.op,comm),comm,site);
  return np_ld_close(&x,comm);
}
#endif
