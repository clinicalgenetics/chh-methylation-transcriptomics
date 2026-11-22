# Extrinsic epigenetic age acceleration (EEAA; Chen et al. 2016, Aging 8:1844-1865).
#
# Hannum age blended with DNA methylation-based estimates of plasmablasts, exhausted
# (CD28-CD45RA-) CD8+ T cells and naive CD8+ T cells, with fixed weights; EEAA is the
# residual of this blended age on chronological age (computed in notebook 08).
#
# Function and parameters follow methylclock::EEAA() (version 1.99.4, commit 665c17d,
# https://github.com/isglobal-brge/methylclock; Copyright (c) 2026 methylclock authors,
# MIT License, same terms as this repository's LICENSE), whose numeric parameters are those
# published in European patent EP 3 494 210 B1. Included here because that version is not
# yet on Bioconductor and requires compilation. The estimators carry no published
# intercept; a constant shift cancels in the residual on age.

eeaa_params <- list(
  plasmablast = c(cg24735235 = -1.22037, cg01372366 = -0.54864, cg25521400 = -0.0983, cg01124420 = 0.016947, 
cg13553498 = 0.027385, cg26164712 = 0.124548, cg20244489 = 0.331334, cg08945443 = 0.503181, 
cg13608166 = 0.860483, cg06245711 = 1.004191),
  cd8exhausted = c(cg07094298 = -32.49636246, cg04683740 = -28.78664576, cg26655856 = -25.17478151, cg14518178 = -24.35041137, 
cg01372366 = -16.41198622, cg09197075 = -15.27271944, cg03132824 = -8.804874405, cg00147638 = -8.585092039, 
cg25020550 = -6.902339858, cg23731272 = -5.103571211, cg22513455 = -4.871530954, cg00495443 = -4.110671958, 
cg08688907 = -4.064796281, cg21912203 = -3.894792915, cg10688297 = -3.798663762, cg10909506 = -1.876296791, 
cg26091609 = -1.134175388, cg00073460 = -1.004094248, cg08454507 = -0.939981734, cg20723792 = -0.583390023, 
cg14969094 = 0.465448502, cg01124420 = 0.625886381, cg06445016 = 3.952559343, cg05217983 = 4.731796544, 
cg03467087 = 4.880162127, cg02988775 = 7.018824197, cg01345395 = 7.432856251, cg16549957 = 7.505678912, 
cg21593149 = 7.508381938, cg00871371 = 10.37906776, cg11685391 = 11.84617862, cg23001918 = 12.97374972, 
cg26485825 = 14.45361589, cg08482359 = 16.60883764, cg13608166 = 51.38004579),
  cd8naive = c(cg15867698 = -285.528, cg17478979 = -218.636, cg25289028 = -179.36, cg10909506 = -129.815, 
cg23001918 = -124.964, cg17820878 = -112.25, cg07107916 = -106.563, cg09025210 = -90.2945, 
cg07899551 = -83.9632, cg03370106 = -79.9871, cg26485825 = -71.6959, cg21097090 = -59.4431, 
cg25130381 = -54.5947, cg16662477 = -47.3162, cg06952412 = -44.2347, cg05392293 = -31.2567, 
cg26720010 = -30.7259, cg04683740 = -23.5495, cg08945443 = -18.568, cg20386303 = -18.4978, 
cg15535471 = -12.5606, cg25020550 = -0.13886, cg24376214 = 3.230951, cg21593149 = 12.30577, 
cg25639084 = 21.31766, cg15989436 = 25.45516, cg02033323 = 35.3506, cg18346531 = 44.4135, cg02989940 = 52.64757, 
cg10274029 = 58.27143, cg07955474 = 67.83256, cg18442362 = 87.38492, cg23876292 = 118.8169, 
cg12966876 = 140.7811, cg17850367 = 156.176, cg01372366 = 180.0996, cg05913271 = 188.7031, 
cg07094298 = 321.4028, cg10493055 = 410.2807),
  centers = c(DNAmAge = 10.398623, PlasmaBlast = 1.515325, CD8pCD28nCD45RAn = 1.540398, CD8.naive = 269.536647
),
  scales = c(DNAmAge = 0.85973614, PlasmaBlast = 0.003915716, CD8pCD28nCD45RAn = 0.136369017, CD8.naive = -1.137203262
),
  weights = c(DNAmAge = 0.9312388, PlasmaBlast = 0.009650902, CD8pCD28nCD45RAn = 0.041428925, CD8.naive = 0.017681373
))

# One cell score: linear combination of beta values over the estimator CpGs present.
# Missing values are filled with the CpG mean across samples.
eeaa_cell_score <- function(B, coefs, what) {
  present <- intersect(names(coefs), rownames(B))
  if (length(present) < length(coefs))
    message(sprintf("EEAA %s estimator: %d of %d CpGs present", what, length(present), length(coefs)))
  if (length(present) < 0.5 * length(coefs)) stop("Too few CpGs for the ", what, " estimator")
  M <- B[present, , drop = FALSE]
  if (anyNA(M)) { mu <- rowMeans(M, na.rm = TRUE); i <- which(is.na(M), arr.ind = TRUE); M[i] <- mu[i[, 1]] }
  colSums(M * coefs[present])
}

# Blended (biological) age before regression on age.
# hannum: Hannum age per sample; betas: CpGs x samples, columns in the same order.
eeaa_blend <- function(hannum, betas) {
  cp <- unique(unlist(lapply(eeaa_params[c("plasmablast", "cd8exhausted", "cd8naive")], names)))
  B  <- betas[intersect(cp, rownames(betas)), , drop = FALSE]
  scores <- cbind(DNAmAge          = hannum,
                  PlasmaBlast      = eeaa_cell_score(B, eeaa_params$plasmablast,  "plasmablast"),
                  CD8pCD28nCD45RAn = eeaa_cell_score(B, eeaa_params$cd8exhausted, "cd8exhausted"),
                  CD8.naive        = eeaa_cell_score(B, eeaa_params$cd8naive,     "cd8naive"))
  std <- sweep(sweep(scores, 2, eeaa_params$centers[colnames(scores)], "-"),
               2, eeaa_params$scales[colnames(scores)], "/")
  as.numeric(std %*% eeaa_params$weights[colnames(std)])
}
