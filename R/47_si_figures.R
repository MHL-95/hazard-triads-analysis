# Draw SI Figures S1-S4 from the analysis workbooks and caches.
# Usage: Rscript R/47_si_figures.R

suppressPackageStartupMessages({library(ggplot2);library(patchwork);library(dplyr);library(tidyr);library(openxlsx);library(igraph);library(ggraph)})
source('R/00_config.R')
fig_dir <- file.path(CFG$out_figs, 'SI_figures')
dir.create(fig_dir, recursive=TRUE, showWarnings=FALSE)
style <- theme_minimal(base_size=10, base_family='sans') + theme(
  panel.grid.minor=element_blank(), plot.title=element_text(face='bold',hjust=0),
  plot.subtitle=element_blank(), plot.margin=margin(5.5,5.5,5.5,5.5))
void_style <- theme_void(base_size=10, base_family='sans') + theme(
  plot.title=element_text(face='bold',hjust=0,margin=margin(b=6)), plot.subtitle=element_blank())
export <- function(p, name, w, h) {
  ggsave(file.path(fig_dir,paste0(name,'.png')),p,width=w,height=h,dpi=600,bg='white')
  ggsave(file.path(fig_dir,paste0(name,'.pdf')),p,width=w,height=h,device=cairo_pdf,bg='white')
}
# SI Figures S1 and S3.
tab_dir <- CFG$out_tables
# Validate both figures' inputs before exporting either figure.
omission_file <- file.path(tab_dir, "stability_edge_removal.xlsx")
iterations <- read.xlsx(omission_file, sheet = "All_iterations")
baseline <- read.xlsx(omission_file, sheet = "Summary")
observed <- baseline$observed[baseline$p_remove == 0]
stopifnot(length(observed) == 1L, round(observed, 3) == 0.829,
          nrow(iterations) == 1500L, !anyNA(iterations$prop_cascade),
          setequal(iterations$p_remove, c(0.1, 0.2, 0.3)))
omission <- iterations %>%
  group_by(p_remove) %>%
  summarise(n = n(), median = median(prop_cascade),
            lo = quantile(prop_cascade, 0.025, type = 7),
            hi = quantile(prop_cascade, 0.975, type = 7),
            .groups = "drop") %>%
  arrange(p_remove)
expected <- matrix(c(0.845, 0.838, 0.852,
                     0.861, 0.849, 0.872,
                     0.877, 0.864, 0.891), nrow = 3, byrow = TRUE)
if (!all(omission$n == 500L) ||
    !all(round(as.matrix(omission[c("median", "lo", "hi")]), 3) == expected)) {
  print(omission)
  stop("Omission summary differs from manuscript; no figures exported.")
}

scc_file <- file.path(tab_dir, "scc_feedback_structure.xlsx")
composition <- read.xlsx(scc_file, sheet = "domain_composition")
cycles <- read.xlsx(scc_file, sheet = "cycle_length_distribution")
scc_summary <- read.xlsx(scc_file, sheet = "core_summary")
robustness <- read.xlsx(scc_file, sheet = "robustness")
n_links <- sum(cycles$core_edges)
n_long <- sum(cycles$core_edges[cycles$shortest_containing_cycle >= 4])
stopifnot(n_links == 1269L, n_long == 903L,
          sum(composition$in_core) == 141L, sum(composition$total) == 244L,
          as.numeric(scc_summary$value[scc_summary$property ==
                       "Induced directed edges"]) == n_links,
          as.numeric(robustness$value[robustness$measure ==
                       "Core edges needing a containing cycle of length >= 4"]) == n_long,
          "GH" %in% composition$domain, !"GE" %in% composition$domain)

# SI Figure S1: proportions throughout; medians and central empirical intervals.
levels_omission <- c("10% removed", "20% removed", "30% removed")
iterations$label <- factor(iterations$label, levels = levels_omission)
omission$label <- factor(sprintf("%.0f%% removed", omission$p_remove * 100),
                         levels = levels_omission)
blue <- "#4682B4"
red <- "#C65343"
proportion_scale <- function() {
  scale_y_continuous(breaks = seq(0.82, 0.90, 0.02),
                     labels = function(x) sprintf("%.2f", x),
                     limits = c(0.82, 0.90), expand = expansion(mult = 0))
}
omission_theme <- theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 13),
        plot.subtitle = element_text(size = 10, colour = "grey35"),
        axis.text.x = element_text(colour = "grey20", size = 11),
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        plot.margin = margin(12, 16, 12, 12))

panel_a <- ggplot(iterations, aes(label, prop_cascade)) +
  geom_hline(yintercept = observed, linetype = "dashed", colour = red,
             linewidth = 0.7) +
  geom_violin(fill = blue, alpha = 0.35, colour = "grey50",
              linewidth = 0.4, trim = TRUE) +
  geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white",
               colour = "grey30", linewidth = 0.5) +
  annotate("label", x = 3.25, y = observed + 0.004,
           label = sprintf("Observed full network: %.3f", observed),
           colour = red, fill = "white", linewidth = 0,
           size = 3.4, hjust = 1) +
  scale_x_discrete(drop = FALSE, labels = levels_omission) +
  proportion_scale() +
  labs(title = "a  Open-021 share under edge omission",
       subtitle = "500 iterations at each omission level",
       x = "Edge omission level", y = "Open-021 share") +
  omission_theme

panel_b <- ggplot(omission, aes(label, median, ymin = lo, ymax = hi)) +
  geom_hline(yintercept = observed, linetype = "dashed", colour = red,
             linewidth = 0.7) +
  geom_errorbar(width = 0.10, colour = blue, linewidth = 0.8) +
  geom_point(colour = blue, size = 3) +
  geom_text(aes(y = hi + 0.002, label = sprintf("%.3f", median)),
            vjust = 0, size = 3.5) +
  scale_x_discrete(drop = FALSE, labels = levels_omission) +
  proportion_scale() +
  labs(title = "b  Median and 95% interval by omission level",
       x = "Edge omission level", y = "Median open-021 share") +
  omission_theme


# SI Figure S3: component domains and shortest cycles.
domain_plot <- composition %>%
  select(domain, in_core, outside_core) %>%
  pivot_longer(c(in_core, outside_core), names_to = "position", values_to = "n") %>%
  mutate(position = factor(position, levels = c("outside_core", "in_core"),
                           labels = c("Outside largest SCC", "In largest SCC")),
         domain = factor(domain, levels = rev(composition$domain)))
scc_theme <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = 10),
        plot.subtitle = element_text(size = 9),
        plot.margin = margin(10, 12, 10, 10))

domain_panel <- ggplot(domain_plot, aes(n, domain, fill = position)) +
  geom_col(width = 0.72) +
  scale_fill_manual(values = c("Outside largest SCC" = "#dfe5ea",
                              "In largest SCC" = "#43978F"),
                    breaks = c("In largest SCC", "Outside largest SCC")) +
  labs(title = paste("a  Domain composition of the largest",
                     "strongly connected component", sep = "\n"),
       subtitle = "141 of 244 hazards lie in one strongly connected component",
       x = "Hazards", y = NULL, fill = NULL) +
  scc_theme +
  theme(legend.position = "top", legend.text = element_text(size = 9),
        panel.grid.major.y = element_blank())

cycle_panel <- cycles %>%
  filter(!is.na(shortest_containing_cycle)) %>%
  ggplot(aes(factor(shortest_containing_cycle), core_edges)) +
  geom_col(width = 0.72, fill = "#649cc9") +
  labs(title = paste("b  Shortest directed cycle containing each link",
                     "in the largest SCC", sep = "\n"),
       subtitle = sprintf("%s of %s links lie only on cycles of length 4 or more",
                          format(n_long, big.mark = ",", trim = TRUE),
                          format(n_links, big.mark = ",", trim = TRUE)),
       x = paste("Length of shortest directed cycle",
                 "containing the link", sep = "\n"),
       y = "Links in the largest SCC") +
  scc_theme + theme(panel.grid.major.x = element_blank())


panel_a <- panel_a + labs(title='(a) Open-021 share under edge omission',subtitle=NULL) + style + theme(panel.grid.major.x=element_blank())
panel_b <- panel_b + labs(title='(b) Median and 95% interval',subtitle=NULL) + style + theme(panel.grid.major.x=element_blank())
# Match the main manuscript's benchmark and observed-value colours.
panel_a$layers[[1]]$aes_params$colour <- '#e1585d'
panel_a$layers[[2]]$aes_params$fill <- '#456990'
panel_a$layers[[4]]$aes_params$colour <- '#e1585d'
panel_b$layers[[1]]$aes_params$colour <- '#e1585d'
panel_b$layers[[2]]$aes_params$colour <- '#456990'
panel_b$layers[[3]]$aes_params$colour <- '#456990'
s2 <- wrap_plots(panel_a,panel_b,ncol=1,heights=c(2,1.3))
export(s2,'figS1_edge_omission',9,9)
domain_panel <- domain_panel + labs(title='(a) Domain composition of the largest SCC',subtitle=NULL) + style + theme(legend.position='top',legend.text=element_text(size=8),panel.grid.major.y=element_blank())
cycle_panel <- cycle_panel + labs(title='(b) Shortest directed cycle containing each link',subtitle=NULL) + style + theme(panel.grid.major.x=element_blank())
s4 <- wrap_plots(domain_panel,cycle_panel,ncol=2)
export(s4,'figS3_scc_cycles',11,4.9)
# SI Figure S2: retained draws, running means, ACF and slowest eligible joint cells.
base <- 'outputs/cache/reciprocity'
folders <- c(C='production_b2000000_t50000_n2500',D='production_b2000000_t100000_n2500')
diags <- read.csv('outputs/reciprocity/mcmc_diagnostics.csv')
cols <- c('#0072B2','#D55E00','#009E73','#CC79A7')
for (m in c('C','D')) {
  cc <- lapply(1:4,function(i)readRDS(file.path(base,folders[m],paste0(m,'_chain',i,'.rds'))))
  slow <- diags[diags$model==m & diags$kind=='joint' & diags$constant==0 & diags$nonzero_draws>=100,]
  slow <- slow$statistic[which.min(slow$ess_bulk)]
  sts <- c('030T','300','connected','mutual_mix_l1',slow)
  labels <- c('030T','300','Connected triads','Mutual-mixing distance',gsub('->',' → ',slow,fixed=TRUE))
  plots <- list()
  for (j in seq_along(sts)) {
    st <- sts[j]
    x <- sapply(cc,function(z)if(st %in% colnames(z$stats))z$stats[,st] else z$joint[,st])
    stopifnot(identical(dim(x),c(2500L,4L)))
    mats <- list(x,apply(x,2,function(y)cumsum(y)/seq_along(y)),sapply(1:4,function(k)as.numeric(acf(x[,k],lag.max=30,plot=FALSE)$acf)))
    for(k in 1:3) {
      mat <- mats[[k]]
      df <- data.frame(draw=rep(if(k==3)0:30 else seq_len(nrow(mat)),4),value=as.vector(mat),chain=factor(rep(1:4,each=nrow(mat))))
      p <- ggplot(df,aes(draw,value,colour=chain)) + geom_line(linewidth=.25,alpha=if(k==1).5 else 1) + scale_colour_manual(values=cols,labels=paste('Chain',1:4)) +
        labs(title=c(paste(labels[j],'trace'),'Running mean','Within-chain ACF')[k],x=if(k==3)'Lag (saved draws)' else 'Saved draw within chain',y=c(labels[j],'Cumulative mean','Autocorrelation')[k],colour=NULL) + style + theme(plot.title=element_text(face='bold',size=10),legend.position='none')
      if(k==3)p <- p + geom_hline(yintercept=0,colour='grey70',linewidth=.25)
      plots[[length(plots)+1]] <- p
    }
  }
  p <- wrap_plots(plots,ncol=3) + plot_annotation(title=if(m=='C')'(a) Deg+Rec' else '(b) Deg+Mix+Rec',theme=theme(plot.title=element_text(face='bold',size=12,family='sans')))
  p <- p + plot_layout(guides='collect') & guides(colour=guide_legend(override.aes=list(alpha=1,linewidth=.4))) & theme(legend.position='bottom',legend.text=element_text(size=9))
  export(p,paste0('figS2_mcmc_',m),11.6667,12.2222)
}
# SI Figure S4: reuse the plots from R/41.
flood <- new.env()
flood$flood_plots_only <- TRUE
source(file.path(CFG$r_dir, '41_worked_example_2021_floods.R'), local = flood)
p_overview <- flood$p_overview + labs(title='(a) Documented HIPs subgraph for the July 2021 floods',subtitle=NULL) + void_style + theme(legend.position='top',legend.box='horizontal',legend.text=element_text(size=8))
p_triads <- flood$p_triads + labs(title=sprintf('(b) Connected triad classes (39 instances across 9 classes)'),subtitle=NULL) + void_style + theme(strip.text=element_text(face='bold',size=8.4),panel.spacing=unit(2,'pt'))
p <- p_overview / p_triads + plot_layout(heights=c(1.5,1))
export(p,'figS4_flood_subgraph',13.2,8.2)
cat('All SI figures exported to',fig_dir,'\n')
