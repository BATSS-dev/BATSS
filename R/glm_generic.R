#' @name print.batss
#' @title Print function for BATSS outputs
#' @description Print method function for objects of class 'batss' (i.e., output of the function [batss.glm]).
#' @param x An object of class 'batss'.
#' @param ... Additional arguments affecting the print produced.
#' @seealso [batss.glm()], the function generating S3 objects of class 'batss'. 
#' @returns Prints information for objects of class 'batss'.
#' @export
print.batss = function(x, ...){
    cat("\n Bayesian adaptive trial Monte Carlo simulation.\n")
    if(!is.null(x$par$RAR)){
        cat(" with response adaptive randomisation (",
            paste(format(x$call$RAR),collapse=" "),
            ")\n",sep="")
    }
    cat(" (",length(x$par$seed)," Monte Carlo samples)\n",sep="")
    cat("\n Variables:\n")
    varw = x$call$var
    if(is.call(varw) && identical(varw[[1]],as.name("list"))){
        labw = as.character(varw)[-1]
    }else{
        labw = sapply(x$par$var,function(v){if(is.function(v)){"<function>"}else{paste(format(v),collapse=" ")}})
    }
    for(i in seq_along(labw)){
        cat("  *",names(x$par$var)[i],":",labw[i],"\n")
    }
    if(!is.null(x$par$RAR)){
        cat("\n Group randomisation:\n")
        cat("  *",format(x$call$RAR),"\n")
    }
    if(!(is.null(x$par$eff.arm) && is.null(x$par$fut.arm))){
      cat("\n Decision rules:\n")
      if(!is.null(x$par$eff.arm)) cat("  * Efficacy: ",format(x$call$eff.arm),"\n")
      if(!is.null(x$par$fut.arm)) cat("  * Futility: ",format(x$call$fut.arm),"\n")
    }
    cat("\n Model:\n")
    cat("  *",format(x$call$model),if (x$type=="surv") "\n" else paste("(with",ifelse(is.null(x$call$link),"identity",x$call$link), "link)\n"))
    cat("\n Call:\n ")
    print(x$call)
}






