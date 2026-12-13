traceback()

library(devtools)
library(MultinomialCI)
library(rexpokit)
library(ape)
library(Rcpp)
library(phylobase)
library(cladoRcpp)
library(BioGeoBEARS)

tr = read.tree("bgb/used_for_bgb/tree3_rep.tre")
geogfn = "bgb/used_for_bgb/Bat Taxa - Geog_data.txt"

tipranges = getranges_from_LagrangePHYLIP(lgdata_fn=geogfn)

load(file="bgb/bgb_output/tree3/unconstrained/tr3DEC_M0_unconstrained_v1.Rdata")
resDEC = res
load(file="bgb/bgb_output/tree3/unconstrained/tr3DEC+J_M0_unconstrained_v1.Rdata")
resDECj = res
load(file="bgb/bgb_output/tree3/unconstrained/tr3DIVALIKE_M0_unconstrained_v1.Rdata")
resDIVALIKE = res
load(file="bgb/bgb_output/tree3/unconstrained/tr3DIVALIKE+J_M0_unconstrained_v1.Rdata")
resDIVALIKEj = res
load(file="bgb/bgb_output/tree3/constrained/tr3BAYAREALIKE+J_M0_constrained_v1.Rdata")
resBAYAREALIKE = res
load(file="bgb/bgb_output/tree3/unconstrained/tr3BAYAREALIKE+j_ML05_M0_unconstrained_v1.Rdata")
resBAYAREALIKEj = res

#######################################################
# Taxa to highlight (fill in with exact tip labels)
#######################################################
highlight_taxa = c('Cistugo_lesueuri',
'Craseonycteris_thonglongyai',
'Furipterus_horrens',
'Hipposideros_commersoni',
'Macrotus_waterhousii',
'Megaderma_lyra',
'Miniopterus_schreibersii',
'Myotis_lucifugus',
'Mystacina_tuberculata',
'Myzopoda_aurita',
'Natalus_stramineus',
'Noctilio_leporinus',
'Nycteris_thebaica',
'Pteronotus_parnellii',
'Rhinolophus_ferrumequinum',
'Rhinonicteris_aurantia',
'Rhinopoma_hardwickii',
'Saccopteryx_bilineata',
'Tadarida_brasiliensis',
'Thyroptera_tricolor') 

highlight_col  = "red"        # color for highlighted tip labels
default_col    = "black"      # color for all other tip labels
use_boxes      = FALSE        # TRUE = also draw colored boxes behind highlighted labels
box_col        = "yellow"

# Warn about names that don't match the tree
missing_taxa = setdiff(highlight_taxa, tr$tip.label)
if (length(missing_taxa) > 0) {
  warning("These taxa were not found in tr$tip.label: ",
          paste(missing_taxa, collapse=", "))
}

# One color per tip, in the same order as tr$tip.label
tip_colors = ifelse(tr$tip.label %in% highlight_taxa, highlight_col, default_col)

# Optional: draw boxes behind highlighted labels (call right after a plot)
add_highlight_boxes = function() {
  if (use_boxes && length(highlight_taxa) > 0) {
    idx = which(tr$tip.label %in% highlight_taxa)
    tiplabels(text=tr$tip.label[idx], tip=idx, adj=0, offset=0.45,
              cex=0.5, frame="rect", bg=box_col, col=highlight_col)
  }
}

pdffn = "bgb/bgb_output/tree3/unconstrained/tr3_niceplot_DEC_vs_DEC+J_unconstrained.pdf"
#######################################################
# Plot settings (edit these to tune readability)
#######################################################
page_w     = 30     # inches; landscape
page_h     = 20
tip_cex    = 0.45
state_cex  = 0.3   # node state labels (text plots)
split_cex  = 0.22   # corner/split labels (text plots)
pie_cex    = 0.45
lab_offset = 0

pdf(pdffn, width=page_w, height=page_h)

scriptdir = np(system.file("extdata/a_scripts", package="BioGeoBEARS"))

# Helper: one call for any model / plot type
plot_bgb = function(results_object, title, what="text", splits=TRUE) {
  out = plot_BioGeoBEARS_results(results_object, title,
          addl_params=list("j"), plotwhat=what,
          label.offset=lab_offset, tipcex=tip_cex,
          statecex=ifelse(what=="pie", pie_cex, state_cex),
          splitcex=ifelse(what=="pie", pie_cex, split_cex),
          titlecex=0.9, plotsplits=splits,
          cornercoords_loc=scriptdir, include_null_range=TRUE,
          tr=tr, tipranges=tipranges, tipcol=tip_colors)
  add_highlight_boxes()
  invisible(out)
}

models = list(
  list(res=resDIVALIKE,  title="BioGeoBEARS DEC on Chiroptera unconstrained"),
  list(res=resDIVALIKEj, title="BioGeoBEARS DEC+J on Chiroptera unconstrained")
)

for (m in models) {
  #plot_bgb(m$res, m$title, what="text", splits=TRUE)    # states + splits
  plot_bgb(m$res, paste(m$title), what="text", splits=FALSE)  # uncluttered root
  #plot_bgb(m$res, m$title, what="pie",  splits=FALSE)   # pies, no split clutter
}

dev.off()
system(paste("open ", pdffn, sep=""))