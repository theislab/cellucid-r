% Hand-written and authoritative: this package runs no documentation generator.
% Edit this file directly. tests/testthat/test-current-contract.R rebuilds
% every call of the \usage block below into a function and compares it to the
% real formals, so the two cannot drift apart.
\name{cellucid_clear_web_cache}
\alias{cellucid_clear_web_cache}
\title{Remove the Cellucid web app kept on this computer}
\usage{
cellucid_clear_web_cache(cache_dir = NULL)
}
\arguments{
\item{cache_dir}{The folder the web app is kept in; \code{tools::R_user_dir("cellucid",
"cache")/web} when \code{NULL}. It is removed whole, so it must be a folder
of its own: the home folder, its parent, the working directory and the file
system root are refused, with an error of class
\code{cellucid_argument_error} whose \code{code} is
\code{"argument-cache-dir"}, and so is a folder whose \file{build.json} is
another program's; a symbolic link is refused too
(\code{cellucid_web_cache_error}, \code{"web-cache-link"}).}
}
\value{
The folder removed, invisibly.
}
\description{
\code{\link{cellucid_view}()} keeps the Cellucid web app in a folder of the
user's, downloaded at first use. Removing it makes the next viewer download it
again; a viewer that runs keeps working.
}
\examples{
cellucid_clear_web_cache(file.path(tempdir(), "cellucid-web-example"))
}
