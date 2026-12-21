\name{np-data-interfaces}
\alias{np-data-interfaces}
\title{Formula Data and Explicit Native Inputs}
\description{
The role of \code{data} depends on the selected interface. It is never a
request to silently ignore a supplied training sample.
}
\details{
Before fitting a model, use \code{summary(\link{npbin}(~ x + z, data))}
to inspect predictor types, distinct profiles and exact ties without
rounding. A numeric code may represent an unordered or ordered category.
Use the same observations you intend to fit. With a numeric response,
\code{y ~ x + z} gives the same predictor inventory.

When profiles repeat naturally, eligible methods can use exact profile
compression on the original data. See \code{np.profile.compress} in
\code{\link{np.options}}.

To round selected numeric predictors before fitting, use
\code{b <- npbin(formula, data, g = 10)} with a suitable
resolution and supply \code{data = b$data} to the model. For new
observations, \code{predict(b, newdata)} applies the stored grid.
Rounding retains all responses and can change the fitted model.

Formula calls use \code{data} for model-frame construction. Supported refits
through a bandwidth object retaining a formula also accept replacement
\code{data}; their established omitted-data and \code{data = NULL} behavior
is unchanged.

For \code{npreg}, \code{npudens}, \code{npudist}, \code{npcdens},
\code{npcdist}, \code{npconmode}, \code{npplreg} and \code{npscoef}, use the saved bandwidth object alone to refit its model,
for example \code{npreg(bws = bw)}. An additional named \code{formula}
must have the same model expression and evaluation environment as the
stored formula. If the bandwidth object has no stored formula, omit
\code{formula}. To change the model, select bandwidths for the new
formula. A formula with numeric bandwidths is an ordinary formula fit.

Native interfaces use explicitly supplied vectors, matrices or data frames.
Where \code{data} is not a native input, even explicitly supplying
\code{data = NULL} is an error. Omit it, supply inputs such as
\code{xdat = d["x"]} and \code{ydat = d$y}, or evaluate the native call inside
\code{with(d, ...)}. Native inputs use ordinary R evaluation, not a data mask.
Directly supplied, unbound native observation names receive this interface
guidance at their existing argument-resolution boundary. No data-mask lookup
is attempted. Existing argument evaluation and method dispatch are preserved. An error in
a supplied expression may therefore occur before the native-data diagnostic;
MPI methods retain their normal error context.
This includes the native IV interfaces: use \code{with(d, npregiv(y, z, w))}
or the supported formula interface.

Some functions genuinely consume a native argument called \code{data}.
In particular, \code{npcopula(bws, data = observations)}, \code{b.star},
\code{npsdeptest} and \code{npsymtest} retain their documented data inputs.
This policy does not change \code{newdata}, native evaluation arguments, or
which input takes precedence during prediction.

Plotting does not generally provide a replacement-data interface. A supplied
\code{data} argument is rejected when the selected plot route does not consume
it, including explicit \code{NULL}. Refit with the intended data and plot the
result, or use supported explicit plotting inputs. The existing partially
linear formula-bandwidth plot route retains its replacement-data support when
its explicit training inputs are omitted.

The diagnostic for unsupported native data is:
\preformatted{`data=` is supported only with the formula interface. For native calls, supply vectors, matrices or data frames directly, or use `with(data, ...)`.}
}
\seealso{\code{\link{npreg}}, \code{\link{npregiv}}, \code{\link{npcopula}}}
\keyword{models}
