mflr_data <- function(study = c("acetone", "ozone")) {
    study <- match.arg(study)
    path <- system.file("extdata", paste0(study, ".rds"), package = "spectralMFLR", mustWork = TRUE)
    a <- readRDS(path)
    if (study == "acetone") {
        x <- a$X
        dimnames(x) <- list(NULL, NULL, paste0("sensor", seq_len(dim(x)[3L])))
        return(list(x = x, y = a$y, grid = seq(0, 1, length.out = dim(x)[2L]),
                    split = a$split, meta = a$meta, unit = "volume percent acetone"))
    }
    list(x = a$X, y = unname(a$y), grid = a$grid, split = a$meta$split,
         meta = a$meta, unit = a$unit, sites = a$sites, hours = a$hours)
}
