# Limpiar el ambiente
rm(list=ls())

# directorio de trabajo
directory <- "/mnt/data/sur/users/mreyes/exp/thiotrichales/results"

# rutas donde se encuentran los siguientes archivos
sub_bin_stats_ext <- "checkm/storage/bin_stats_ext.tsv" # archivo bin_stats_ext.tsv - CheckM
sub_bin_stats_analyze <- "checkm/storage/bin_stats.analyze.tsv" # bin_stats.analyze.tsv - CheckM
sub_dir_antismash <- "antismash/antismash8_loose" # output de antismash
sub_dir_prokka <- "prokka" # output de prokka - una carpeta para cada genoma
sub_archivo_ids <- NULL # opcional archivo txt con los genomas que se quiera procesar - sino se tiene se deja como NULL

archivo_salida <- "tabla_genomas.csv" # ruta donde se quiere guardar el archivo csv

# Solo para decir que si la carpeta empieza con un / es una ruta absoluta
ruta <- function(sub) {
  if (is.null(sub)) return(NULL)
  if (startsWith(sub, "/")) sub else file.path(directory, sub)
}

# extraer el valor numerico del completeness
extraer_valor <- function(lineas, clave) {
  patron <- paste0("'", clave, "': *(-?[0-9.]+([Ee][-+]?[0-9]+)?)")
  m <- regmatches(lineas, regexec(patron, lineas))
  vapply(m, function(x) if (length(x) >= 2) as.numeric(x[2]) else NA_real_, numeric(1))
}

# lee un bin_stats*.tsv de CheckM (ID \t {diccionario}) y devuelve un data.frame
leer_bin_stats <- function(archivo, claves) {
  lineas <- readLines(archivo, warn = FALSE)
  lineas <- lineas[nzchar(lineas)]
  out <- data.frame(genoma = trimws(sub("\t.*$", "", lineas)), stringsAsFactors = FALSE)
  for (col in names(claves)) out[[col]] <- extraer_valor(lineas, claves[[col]])
  out
}

# suma los pares de bases de todos los *.regionN.gbk de cada genoma
bp_bgcs_por_genoma <- function(dir_antismash) {
  dirs <- list.dirs(dir_antismash, recursive = FALSE, full.names = TRUE)
  bp <- vapply(dirs, function(d) {
    gbks <- list.files(d, pattern = "\\.region[0-9]+\\.gbk$", recursive = TRUE, full.names = TRUE)
    sum(vapply(gbks, function(f) {
      as.numeric(strsplit(trimws(readLines(f, n = 1, warn = FALSE)), "[[:space:]]+")[[1]][3])
    }, numeric(1)))
  }, numeric(1))
  data.frame(genoma = basename(dirs), bp_bgcs = unname(bp), stringsAsFactors = FALSE)
}

# lee el archivo txt de cada genoma y extrae el numero de secuencia codificantes CDS
cds_por_genoma <- function(dir_prokka) {
  dirs <- list.dirs(dir_prokka, recursive = FALSE, full.names = TRUE)
  cds <- vapply(dirs, function(d) {
    for (f in list.files(d, pattern = "\\.txt$", full.names = TRUE)) {
      l <- grep("^CDS:", readLines(f, warn = FALSE), value = TRUE)
      if (length(l)) return(as.numeric(sub("^CDS:[[:space:]]*", "", l[1])))
    }
    NA_real_
  }, numeric(1))
  data.frame(genoma = basename(dirs), cds_count = unname(cds), stringsAsFactors = FALSE)
}

tabla_genomas <- function(bin_stats_ext = NULL,  
                          bin_stats_analyze = NULL,  
                          dir_antismash = NULL,  
                          dir_prokka = NULL,  
                          archivo_ids = NULL,  
                          salida= "tabla_genomas.csv",
                          ordenar_por_tamano = TRUE) {
  
  piezas <- list()
  # No se encontraron los datos de completeness, contamination o genome size
  if (!is.null(bin_stats_ext)) {
    piezas$ext <- leer_bin_stats(bin_stats_ext, c(completeness   = "Completeness",
                                                  contaminacion  = "Contamination",
                                                  tamano_genoma  = "Genome size"))
  }
  if (!is.null(bin_stats_analyze)) {
    an <- leer_bin_stats(bin_stats_analyze, c(tamano_analyze = "Genome size"))
    piezas$an <- an
  }
  # No se encontro el directorio de antismash
  if (!is.null(dir_antismash)) {
    if (!dir.exists(dir_antismash)) stop("No se encontro el directorio de antismash: ", dir_antismash)
    piezas$bgc <- bp_bgcs_por_genoma(dir_antismash)
  }
  # No se encontro el directorio de prokka
  if (!is.null(dir_prokka)) {
    if (!dir.exists(dir_prokka)) stop("No se encontro el directorio de prokka ", dir_prokka)
    piezas$prokka <- cds_por_genoma(dir_prokka)
  }
  
  # No se dio ningun archivo de entrada 
  if (length(piezas) == 0 && is.null(archivo_ids)) stop("No diste ningún archivo de entrada.")
  
  # Esto es una verificacion de ID de cada genoma para evitar que haya repetidos, donde un genoma no tenga
  # algun valor en alguno de los campos o que no se encontrara en ningun lado si se puso en el archivo txt de entrada. 
  todos <- unique(unlist(lapply(piezas, `[[`, "genoma")))
  for (nm in names(piezas)) {
    ids_p <- piezas[[nm]]$genoma
    if (anyDuplicated(ids_p))
      warning("[", nm, "] IDs duplicados: ", paste(head(unique(ids_p[duplicated(ids_p)]), 5), collapse = ", "), call. = FALSE)
    falt <- setdiff(todos, ids_p)
    if (length(falt))
      warning("[", nm, "] no tiene ", length(falt), " IDs que sí están en otra fuente.: ",
              paste(head(falt, 5), collapse = ", "), "). Revisa que los IDs se escriban igual.", call. = FALSE)
  }
  if (!is.null(archivo_ids)) {
    ids_f <- trimws(readLines(archivo_ids, warn = FALSE)); ids_f <- ids_f[nzchar(ids_f)]
    sin <- setdiff(ids_f, todos)
    if (length(sin))
      warning("IDs de archivo_ids (entrada) que no aparecen en ninguna fuente: ", paste(head(sin, 5), collapse = ", "), call. = FALSE)
  }
  
  # tabla base: IDs
  if (!is.null(archivo_ids)) {
    ids <- trimws(readLines(archivo_ids, warn = FALSE)); ids <- ids[nzchar(ids)]
    tab <- data.frame(genoma = ids, stringsAsFactors = FALSE)
  } else {
    tab <- data.frame(genoma = unique(unlist(lapply(piezas, `[[`, "genoma"))),
                      stringsAsFactors = FALSE)
  }
  for (p in piezas) tab <- merge(tab, p[!duplicated(p$genoma), ], by = "genoma", all.x = TRUE, sort = FALSE)
  
  # Asegurar que todas las columnas se encuentren 
  for (col in c("completeness", "contaminacion", "tamano_genoma", "tamano_analyze", "bp_bgcs", "cds_count"))
    if (is.null(tab[[col]])) tab[[col]] <- NA_real_
  # Si el tamaño del genoma no se encuentra en el archivo bin_stats_ext.tsv se busca en  analyze 
  tab$tamano_genoma <- ifelse(is.na(tab$tamano_genoma), tab$tamano_analyze, tab$tamano_genoma)
  tab$tamano_analyze <- NULL
  
  # Caso donde hay genomas genomas sin regiones predicas de antismash
  if (!is.null(dir_antismash)) tab$bp_bgcs[is.na(tab$bp_bgcs)] <- 0
  
  # Solo para convertir los pares de bases extraidas de los BGC en porcentaje, la formula es: 
  tab$porcentaje_bgc <- ifelse(!is.na(tab$bp_bgcs) & !is.na(tab$tamano_genoma) & tab$tamano_genoma > 0,
                               tab$bp_bgcs / tab$tamano_genoma * 100, NA_real_)
  
  # Orden por tamaño (de menor a mayor) salvo que se de archivo_ids
  if (is.null(archivo_ids) && ordenar_por_tamano && any(!is.na(tab$tamano_genoma)))
    tab <- tab[order(tab$tamano_genoma), ]
  
  tab <- tab[, c("genoma", "completeness", "contaminacion", "tamano_genoma", "cds_count", "bp_bgcs", "porcentaje_bgc")]
  na_por_col <- colSums(is.na(tab))
  if (any(na_por_col > 0))
    message("NAs por columna: ", paste(names(na_por_col)[na_por_col > 0], na_por_col[na_por_col > 0], sep = "=", collapse = ", "))
  write.csv(tab, salida, row.names = FALSE, na = "NA")
  message("Listo: ", nrow(tab), " genomas guardados en ", salida)
  invisible(tab)
}

# Llamada a la funcion
tabla_genomas(
  bin_stats_ext     = ruta(sub_bin_stats_ext),
  bin_stats_analyze = ruta(sub_bin_stats_analyze),
  dir_antismash     = ruta(sub_dir_antismash),
  dir_prokka        = ruta(sub_dir_prokka),
  archivo_ids       = ruta(sub_archivo_ids),
  salida            = archivo_salida
)
