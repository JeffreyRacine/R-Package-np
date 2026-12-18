/* Build a chain per exact target within one original owner and packet.
 * All self exclusions still visit the physical donor vector in order. */
typedef struct {
  int next;
  int follower;
} NPTrainingLink;

static NPTrainingLink *np_training_links(const int *group, int n, int chunk,
                                        int rank, int stride)
{
  NPTrainingLink *links = (NPTrainingLink *)R_alloc(n, sizeof(*links));
  int *last = (int *)R_alloc(n/2, sizeof(*last));
  for(int i=0; i<n/2; ++i) last[i] = -1;
  for(int start=0; start<n; start+=chunk) {
    const int limit = MIN(n,start+chunk);
    for(int i=start+rank; i<limit; i+=stride) {
      const int g = group[i]-1;
      const int prev = last[g];
      links[i].next = -1;
      links[i].follower = prev >= start;
      if(prev >= start) links[prev].next = i;
      last[g] = i;
    }
  }
  return links;
}

/* The leader used the original precision policy and adjoint solve.
 * Only reuse the identical row. Never copy a normalized residual. */
static int np_training_apply_links(const NPTrainingLink *links, int leader,
    NPRegressionGeneralLPFitOwner *owner, NPRegressionResidualPreparation *prep,
    const double *weights, int precise, int unregularized, double *means,
    double *packet, int width, int stride)
{
  if(packet != NULL && width != 4) return 0;
  for(int j=links[leader].next; j>=0; j=links[j].next) {
    if(!(precise ?
         np_regression_precision_residual(&owner->precision,prep,j,unregularized) :
         np_regression_hc0_lp_prepare_row(owner->basis,owner->nterms,
            owner->solve_workspace.rhs_work,weights,prep,j,unregularized))) return 0;
    if(packet != NULL) {
      const int self = prep->evaluation_to_donor[j];
      double *out = packet + (size_t)((j-leader)/stride)*width;
      out[0] = packet[0];
      out[1] = prep->normalized_residual[self];
      out[2] = prep->information[self];
      out[3] = 0.0;
    } else {
      means[j] = means[leader];
    }
  }
  return 1;
}
