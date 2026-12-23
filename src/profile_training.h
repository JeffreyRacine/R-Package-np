/* Build a chain per exact target within one original owner and packet.
 * The first member consumes the physical donor vector in order. */
typedef struct {
  int next;
  int follower;
} NPTrainingLink;

/* A mixed target can share an ordinary row without qualifying for a
 * different numerical solver. The caller already requires fixed,
 * unbounded, dense training and a verified complete partition. */
static int np_training_mixed_eligible(const NPRegressionGeneralLPFitCall *call)
{
  if(!call->ordinary_response || call->all_large_kernel_rows ||
     call->kernel_route || call->num_reg_continuous < 1 ||
     !(call->num_reg_unordered || call->num_reg_ordered)) return 0;
  for(int k=0; k<call->num_reg_continuous; ++k)
    if(call->kernel_c[k] != CK_GAUSS2) return 0;
  return 1;
}

#ifdef MPI2
/* Each fixed-width slot retains its transport owner. Only the target
 * indices visiting those slots can move. No donor array is permuted. */
static int *np_training_schedule(const int *group, int n, int chunk,
                                 int stride, NPTrainingLink *links,
                                 int groups, int *last, int *order)
{
  for(int g=0;g<groups;++g) last[g]=-1;
  for(int i=n;i-- > 0;) {
    const int g=group[i]-1;
    links[i].next=last[g];
    last[g]=i;
  }
  int g=0, next=last[0];
  int total=0, busiest=0;
  for(size_t a=0;a<(size_t)n;a+=chunk) {
    size_t end=MIN(a+chunk,(size_t)n);
    int peak=0;
    for(int rank=0;rank<stride;++rank) {
      int count=0, prev=-1;
      for(size_t k=a+rank;k<end;k+=stride) {
        if(g!=prev) { ++count; prev=g; }
        order[k]=next;
        next=links[next].next;
        if(next<0 && ++g<groups) next=last[g];
      }
      total+=count;
      if(count>peak) peak=count;
    }
    busiest+=peak;
  }
  for(int i=0;i<groups;++i) last[i]=-1;
  int old_total=0, old_busiest=0;
  for(size_t a=0;a<(size_t)n;a+=chunk) {
    size_t end=MIN(a+chunk,(size_t)n);
    int peak=0;
    for(int rank=0;rank<stride;++rank) {
      int count=0;
      for(size_t k=a+rank;k<end;k+=stride) {
        int id=group[k]-1;
        if(last[id]!=(int)(a+rank)) ++count;
        last[id]=(int)(a+rank);
      }
      old_total+=count;
      if(count>peak) peak=count;
    }
    old_busiest+=peak;
  }
  return total<=old_total && busiest<old_busiest ? order : NULL;
}
#endif

static NPTrainingLink *np_training_links(const int *group, int n, int chunk,
                                        int rank, int stride, int **permutation,
                                        void **storage)
{
  NPTrainingLink *links;
  int *last, groups = 0;
  const int *order = NULL;
  for(int i=0; i<n; ++i) if(group[i]>groups) groups=group[i];
#ifdef MPI2
  if(permutation) {
    /* The public entry has checked the partition. One allocation is
     * owned by the existing fit unwind handler. Reuse last for both
     * schedules, then for the assigned lane's links. */
    const size_t unit = sizeof(*links) + sizeof(int);
    if((size_t)groups > SIZE_MAX/sizeof(int) ||
       (size_t)n > (SIZE_MAX-(size_t)groups*sizeof(int))/unit)
      return NULL;
    size_t bytes = (size_t)n*unit + (size_t)groups*sizeof(int);
    *storage = malloc(bytes);
    if(!*storage) return NULL;
    links = (NPTrainingLink *)*storage;
    last = (int *)(links+n);
    *permutation = np_training_schedule(group,n,chunk,stride,links,
                                        groups,last,last+groups);
    order = *permutation;
  } else
#endif
  {
    links = (NPTrainingLink *)R_alloc(n,sizeof(*links));
    last = (int *)R_alloc(groups,sizeof(*last));
  }
  for(int i=0; i<groups; ++i) last[i] = -1;
  for(size_t start=0; start<(size_t)n; start+=chunk) {
    const size_t limit = MIN((size_t)n,start+chunk);
    for(size_t i=start+rank; i<limit; i+=stride) {
      const int row = order ? order[i] : (int)i;
      const int g = group[row]-1;
      const int prev = last[g];
      links[row].next = -1;
      links[row].follower = 0;
      if(prev >= (int)start) {
        const int before = order ? order[prev] : prev;
        links[before].next = row;
        links[row].follower = links[before].follower + (int)((i-prev)/stride);
      }
      last[g] = (int)i;
    }
  }
  return links;
}

/* The leader used the original precision policy and adjoint solve.
 * Reuse only verified geometry. Preserve each individual self deletion. */
static int np_training_apply_links(const NPTrainingLink *links, int leader,
    NPRegressionGeneralLPFitOwner *owner, NPRegressionResidualPreparation *prep,
    const double *weights, int precise, int unregularized, double *means,
    double *packet, int width, const NPProfileResidual *memo)
{
  if(packet != NULL && width != 4) return 0;
  if(links[leader].next < 0) return 1;
  const int first = prep->evaluation_to_donor[leader];
  const double *support = precise ? owner->precision.weights : weights;
  long double wr = 0.0L;
  int ready = memo && support[first] != 0.0 &&
              prep->information[first] == NP_RESIDUAL_IDENTIFIED;
  if(ready) {
    if(precise) wr = owner->precision.row[first];
    else ready = np_regression_lp_projected_weight(owner->basis,owner->nterms,
                   owner->solve_workspace.rhs_work,weights[first],first,&wr);
  }
  int pivot = first;
  NPProfileResidual extra;
  for(int j=links[leader].next; j>=0; j=links[j].next) {
    const int self = prep->evaluation_to_donor[j];
    int route = NP_PROFILE_POLICY;
    long double wi = 0;
    const int same = ready && support[self] == support[pivot];
    if(same) {
      if(precise) wi = owner->precision.row[self];
      else if(!np_regression_lp_projected_weight(owner->basis,owner->nterms,
                owner->solve_workspace.rhs_work,weights[self],self,&wi)) return 0;
      /* The projection already includes any ridge. The observed donor
       * influences, support and status determine shareability. */
      long double wp=wr, wj=wi;
      /* Preserve the original exact-copy path. A range refusal still
       * follows the existing per-follower disposition. */
      int usable=1;
      if(memo->shift) {
        usable=0;
        if(!(wr==wi && prep->response[pivot]==prep->response[self])){
          const long double x=scalbnl(wr,-memo->shift), y=scalbnl(wi,-memo->shift);
          if(isnormal(x) && isnormal(y) && scalbnl(x,memo->shift)==wr &&
             scalbnl(y,memo->shift)==wi) {
            wp=x; wj=y; usable=1;
          }
        }
      }
      route = usable ? np_profile_residual_value(memo,wp,wj,prep->response[pivot],
                              prep->response[self],prep->normalized_residual+self) :
                      NP_PROFILE_RANGE;
      if(route != NP_PROFILE_SHARED) {
        long double value;
        if(np_profile_residual_shift(memo,route,wp,wp,wj,prep->response[pivot],
                                    prep->response[self],prep->normalized_residual[pivot],&value)) {
          prep->normalized_residual[self] = (double)value;
          route = NP_PROFILE_SHARED;
        }
      }
    }
    if(route == NP_PROFILE_SHARED) {
      prep->information[self] = NP_RESIDUAL_IDENTIFIED;
    } else if(pivot != first) {
      ++prep->profile_refused;
      if(packet != NULL) {
        double *out = packet + (size_t)links[j].follower*width;
        out[0] = packet[0];
        out[1] = NA_REAL;
        out[2] = NP_RESIDUAL_INVALID;
        out[3] = -2.0; /* Refused follower, never first in its packet. */
      } else {
        means[j] = means[leader];
        prep->information[self] = NP_RESIDUAL_INVALID;
      }
      continue;
    } else {
      /* Use the original owner once, recentering the memo at this row.
       * The moment exclusions and normalization now have the same self. */
      ++prep->profile_extra;
      /* Use the scale already measured by the physical off-diagonal pass.
       * Restore the absent donor before choosing units for the single
       * permitted recenter. The unscaled residual, solve and support stand. */
      /* After changing the excluded observation, the old pivot enters
       * the sum. A larger off-diagonal peak cannot be the new exclusion.
       * Never change units on a previously usable second memo. */
      const int still_unsafe=same && memo->unsafe && isfinite(wi) && isfinite(wr)
           && (fabsl(wr)>2.0L || memo->peak>fabsl(wi));
      const long double peak=still_unsafe ?
        fmaxl(memo->peak,fmaxl(fabsl(wr),fabsl(wi))) : 0.0L;
      pivot = self;
      wr = wi;
      extra = (NPProfileResidual){.centre = prep->response[self],
                                  .shift = peak>2.0L && isfinite(peak) ? ilogbl(peak) : 0,
                                  .unsafe = !np_profile_range(0.0L,prep->response[self])};
      if(!(precise ?
           np_regression_precision_residual(&owner->precision,prep,j,unregularized,&extra) :
           np_regression_hc0_lp_prepare_row(owner->basis,owner->nterms,
              owner->solve_workspace.rhs_work,weights,prep,j,unregularized,&extra))) return 0;
      memo = &extra;
      ready = same && prep->information[pivot] == NP_RESIDUAL_IDENTIFIED;
    }
    if(packet != NULL) {
      double *out = packet + (size_t)links[j].follower*width;
      out[0] = packet[0];
      out[1] = prep->normalized_residual[self];
      out[2] = prep->information[self];
      /* Zero through two are reserved for the ordinary status.
       * Exact integer target identity travels in that same slot. */
      out[3] = (double)j + 3.0;
    } else {
      means[j] = means[leader];
    }
  }
  return 1;
}
