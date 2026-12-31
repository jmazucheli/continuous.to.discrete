## places the generated functions in the workspace, where other packages find them
in_workspace <- function(funs, code)
{
  list2env(funs, envir = globalenv())
  on.exit(rm(list = names(funs), envir = globalenv()))
  force(code)
}
