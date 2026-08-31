suppressPackageStartupMessages(library(ieugwasr))

jwt <- ieugwasr::get_opengwas_jwt()
if (!nzchar(jwt)) {
  stop("No OpenGWAS JWT is configured. See https://api.opengwas.io/")
}
cat("OpenGWAS JWT is configured (token value not printed).\n")
profile <- ieugwasr::user()
cat("Authenticated account:", profile$user$uid, "\n")
cat("JWT valid until:", profile$user$jwt_valid_until, "\n")
