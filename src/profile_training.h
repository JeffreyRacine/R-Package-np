/* Build a chain per exact target within one original owner and packet.
 * The first member consumes the physical donor vector in order. */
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
    double *packet, int width, int stride, const NPProfileResidual *memo)
{
  if(packet != NULL && width != 4) return 0;
  if(links[leader].next < 0) return 1;
  const int first = prep->evaluation_to_donor[leader];
  const double *support = precise ? owner->precision.weights : weights;
  long double wr = 0.0L;
  int ready = memo && unregularized && support[first] != 0.0 &&
              prep->information[first] == NP_RESIDUAL_IDENTIFIED;
  if(ready) {
    if(precise) wr = owner->precision.row[first];
    else ready = np_regression_lp_projected_weight(owner->basis,owner->nterms,
                   owner->solve_workspace.rhs_work,weights[first],first,&wr);
  }
  for(int j=links[leader].next; j>=0; j=links[j].next) {
    const int self = prep->evaluation_to_donor[j];
    int route = NP_PROFILE_POLICY;
    if(ready && support[self] == support[first]) {
      long double wi;
      if(precise) wi = owner->precision.row[self];
      else if(!np_regression_lp_projected_weight(owner->basis,owner->nterms,
                owner->solve_workspace.rhs_work,weights[self],self,&wi)) return 0;
      route = np_profile_residual_value(memo,wr,wi,prep->response[first],
                                       prep->response[self],prep->normalized_residual+self);
    }
    if(route == NP_PROFILE_SHARED) {
      prep->information[self] = NP_RESIDUAL_IDENTIFIED;
    } else if(!(precise ?
         np_regression_precision_residual(&owner->precision,prep,j,unregularized,NULL) :
         np_regression_hc0_lp_prepare_row(owner->basis,owner->nterms,
            owner->solve_workspace.rhs_work,weights,prep,j,unregularized,NULL))) return 0;
    if(packet != NULL) {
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
