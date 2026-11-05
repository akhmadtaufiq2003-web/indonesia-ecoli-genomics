#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ape); library(ggplot2); library(dplyr); library(tidyr)
  library(readr); library(cowplot); library(ggtree); library(scales)
})

ROOT <- path.expand("~/THESIS_WGS")
CLASS <- file.path(ROOT,"22_virulencefinder_189","consolidated","virulence_molecular_classification_189.tsv")
META  <- file.path(ROOT,"00_metadata","tree_annotation_189.tsv")
TREE  <- file.path(ROOT,"19_pangenome_189","bactopia-runs","pangenome-20261007-212807","core-genome.treefile")
OUT   <- file.path(ROOT,"22_virulencefinder_189","figures")
dir.create(OUT, recursive=TRUE, showWarnings=FALSE)

dat <- read_tsv(CLASS, show_col_types=FALSE)
meta <- read_tsv(META, show_col_types=FALSE)
tr <- read.tree(TREE)

dat <- dat %>%
  left_join(meta %>% select(Experiment_Accession,Phylogroup_meta=Phylogroup,ST_meta=ST),
            by="Experiment_Accession") %>%
  mutate(
    Phylogroup=ifelse(is.na(Phylogroup)|Phylogroup=="",Phylogroup_meta,Phylogroup),
    ST=ifelse(is.na(ST)|ST=="",ST_meta,ST)
  )

collection_palette <- c(
 "Bloodstream/invasive"="#F8766D","Bloodstream/Invasive"="#F8766D",
 "Bloodstream"="#F8766D","Invasive"="#F8766D",
 "Intestinal carriage"="#00BFC4","Intestinal Carriage"="#00BFC4","Carriage"="#00BFC4")
phylo_palette <- c(A="#E76F51",B1="#F4A261",B2="#9CA83A",C="#52B788",
                   cladeI="#2A9D8F",D="#3A86C8",E="#5778C8",F="#9B6DCA",G="#D05C9D")

groups <- unique(dat$Analysis_Group)
if(all(c("Bloodstream/invasive","Intestinal carriage") %in% groups)){
  group_levels <- c("Bloodstream/invasive","Intestinal carriage")
} else if(all(c("Bloodstream/Invasive","Intestinal carriage") %in% groups)){
  group_levels <- c("Bloodstream/Invasive","Intestinal carriage")
} else { group_levels <- groups }

marker_map <- c(
 "papA_or_papC_present"="papA/papC","sfa_or_foc_present"="sfa/foc",
 "afa_or_dra_present"="afa/dra","iutA_present"="iutA","kpsMII_present"="kpsMII",
 "chuA_present"="chuA","fyuA_present"="fyuA","vat_present"="vat","yfcV_present"="yfcV",
 "hlyF_present"="hlyF","iss_present"="iss","iroN_present"="iroN","ompT_present"="ompT",
 "ibeA_present"="ibeA","kpsMII_K1_present"="kpsMII_K1")
marker_order <- unname(marker_map)

long <- dat %>%
  select(Experiment_Accession,Analysis_Group,Phylogroup,all_of(names(marker_map))) %>%
  pivot_longer(all_of(names(marker_map)), names_to="marker_col", values_to="present") %>%
  mutate(Marker=factor(marker_map[marker_col], levels=marker_order),
         present=as.integer(present))

# ---------------- Panel A ----------------
prev <- long %>%
  group_by(Analysis_Group,Marker) %>%
  summarise(n_positive=sum(present==1,na.rm=TRUE),N=n(),prevalence=n_positive/N,.groups="drop") %>%
  mutate(Analysis_Group=factor(Analysis_Group,levels=group_levels))

pA <- ggplot(prev,aes(Marker,prevalence,fill=Analysis_Group)) +
  geom_col(position=position_dodge(.78),width=.68) +
  geom_text(aes(label=paste0(n_positive,"/",N),group=Analysis_Group),
            position=position_dodge(.78),vjust=-.25,size=2.15) +
  scale_fill_manual(values=collection_palette,drop=FALSE) +
  scale_y_continuous(labels=percent_format(accuracy=1),breaks=seq(0,1,.25),
                     limits=c(0,1.04),expand=expansion(mult=c(0,.01))) +
  labs(x=NULL,y="Prevalence",fill=NULL) +
  theme_classic(base_size=9.5) +
  theme(axis.text.x=element_text(angle=45,hjust=1,size=7.7),
        legend.position="top",legend.text=element_text(size=8),
        plot.margin=margin(6,4,4,4))

# ---------------- Panel B ----------------
dp <- dat %>% mutate(Analysis_Group=factor(Analysis_Group,levels=group_levels))
pB <- ggplot(dp,aes(Analysis_Group,VirulenceFinder_distinct_gene_count,fill=Analysis_Group)) +
  geom_violin(trim=FALSE,alpha=.30,color="grey35",linewidth=.35) +
  geom_boxplot(width=.18,outlier.shape=NA,alpha=.78,linewidth=.35) +
  geom_jitter(width=.08,size=.82,alpha=.43) +
  scale_fill_manual(values=collection_palette,drop=FALSE) +
  labs(x=NULL,y="Distinct virulence genes per isolate") +
  theme_classic(base_size=9.5) +
  theme(legend.position="none",axis.text.x=element_text(angle=20,hjust=1,size=8.2))

# ---------------- Panel C tree ----------------
if(length(intersect(tr$tip.label,dat$Experiment_Accession)) < 180)
  stop("Tree labels do not adequately match Experiment_Accession.")

# descendant-tip helper
desc_tips <- function(tree,node){
  nt <- length(tree$tip.label)
  kids <- tree$edge[tree$edge[,1]==node,2]
  if(length(kids)==0) return(if(node<=nt) node else integer(0))
  unique(unlist(lapply(kids,function(k) if(k<=nt) k else desc_tips(tree,k))))
}

major_sts <- c("ST131","ST216","ST48","ST405","ST38","ST2690","ST155")
aud <- lapply(major_sts,function(stx){
  tips <- dat %>% filter(ST==stx,Experiment_Accession %in% tr$tip.label) %>% pull(Experiment_Accession)
  if(length(tips)<3) return(data.frame(ST=stx,n=length(tips),node=NA,desc_n=NA,purity=NA,label=FALSE))
  node <- getMRCA(tr,tips)
  desc <- tr$tip.label[desc_tips(tr,node)]
  purity <- length(intersect(desc,tips))/length(desc)
  data.frame(ST=stx,n=length(tips),node=node,desc_n=length(desc),purity=purity,label=purity>=.80)
}) %>% bind_rows()
write_tsv(aud,file.path(OUT,"major_ST_clade_label_audit.tsv"))

pTree <- ggtree(tr,linewidth=.28)
td <- pTree$data %>%
  left_join(dat %>% select(Experiment_Accession,Phylogroup),
            by=c("label"="Experiment_Accession"))
pTree$data <- td
pTree <- pTree +
  geom_tippoint(aes(color=Phylogroup),size=.78,alpha=.95) +
  scale_color_manual(values=phylo_palette,na.value="grey70",guide="none") +
  theme_tree2() +
  theme(axis.text.x=element_text(size=6.7),axis.title.x=element_blank(),
        plot.margin=margin(2,5,2,2))
xmax <- max(pTree$data$x,na.rm=TRUE)

for(i in seq_len(nrow(aud))){
  if(isTRUE(aud$label[i])){
    pTree <- pTree + geom_cladelab(node=aud$node[i],
      label=paste0(aud$ST[i]," (n=",aud$n[i],")"),
      align=TRUE,offset=xmax*.010,offset.text=xmax*.007,
      barsize=.32,fontsize=2.15,hjust=0)
  }
}

tippos <- pTree$data %>% filter(isTip) %>% select(label,y) %>%
  rename(Experiment_Accession=label)
dy <- dat %>% inner_join(tippos,by="Experiment_Accession")
yl <- c(.5,length(tr$tip.label)+.5)

# side strips
pPhy <- ggplot(dy,aes(1,y,fill=Phylogroup)) +
  geom_tile(width=1,height=1) + scale_fill_manual(values=phylo_palette,na.value="grey85") +
  scale_y_continuous(limits=yl,expand=c(0,0)) + scale_x_continuous(expand=c(0,0)) +
  theme_void() + theme(legend.position="none",plot.margin=margin(2,0,2,0))
pColl <- ggplot(dy,aes(1,y,fill=Analysis_Group)) +
  geom_tile(width=1,height=1) + scale_fill_manual(values=collection_palette,drop=FALSE) +
  scale_y_continuous(limits=yl,expand=c(0,0)) + scale_x_continuous(expand=c(0,0)) +
  theme_void() + theme(legend.position="none",plot.margin=margin(2,0,2,0))

# grouped marker heatmap
group_map <- c(
 "papA/papC"="ExPEC criterion","sfa/foc"="ExPEC criterion","afa/dra"="ExPEC criterion",
 "iutA"="ExPEC criterion","kpsMII"="ExPEC criterion",
 "chuA"="UPEC-associated","fyuA"="UPEC-associated","vat"="UPEC-associated","yfcV"="UPEC-associated",
 "hlyF"="ColV/APEC-associated","iss"="ColV/APEC-associated",
 "iroN"="ColV/APEC-associated","ompT"="ColV/APEC-associated",
 "ibeA"="NMEC-associated","kpsMII_K1"="NMEC-associated")
group_order <- c("ExPEC criterion","UPEC-associated","ColV/APEC-associated","NMEC-associated")

heat <- dy %>%
  select(Experiment_Accession,y,all_of(names(marker_map))) %>%
  pivot_longer(all_of(names(marker_map)),names_to="marker_col",values_to="present") %>%
  mutate(Marker=marker_map[marker_col],
         Marker=factor(Marker,levels=marker_order),
         Marker_Group=factor(group_map[as.character(Marker)],levels=group_order),
         present=as.integer(present))

pHeat <- ggplot(heat,aes(Marker,y,fill=factor(present))) +
  geom_tile(width=1,height=1,linewidth=.05,color="grey90") +
  facet_grid(.~Marker_Group,scales="free_x",space="free_x",switch="x") +
  scale_fill_manual(values=c("0"="white","1"="black"),
                    labels=c("Absent","Present"),name=NULL) +
  scale_y_continuous(limits=yl,expand=c(0,0)) +
  labs(x=NULL,y=NULL) +
  theme_minimal(base_size=8.3) +
  theme(panel.grid=element_blank(),panel.spacing.x=grid::unit(1.3,"mm"),
        axis.text.y=element_blank(),axis.ticks.y=element_blank(),
        axis.text.x=element_text(angle=45,hjust=1,size=7.2),
        strip.placement="outside",
        strip.background=element_rect(fill="grey95",color="grey75",linewidth=.25),
        strip.text.x=element_text(size=7,face="bold"),
        legend.position="top",legend.justification="left",
        legend.key.size=grid::unit(.34,"cm"),
        plot.margin=margin(2,2,2,3))

headPhy <- ggdraw()+draw_label("Phylogroup",x=.5,y=.5,angle=90,size=7)
headColl <- ggdraw()+draw_label("Collection",x=.5,y=.5,angle=90,size=7)
stripPhy <- plot_grid(headPhy,pPhy,ncol=1,rel_heights=c(.10,.90))
stripColl <- plot_grid(headColl,pColl,ncol=1,rel_heights=c(.10,.90))

panelCbody <- plot_grid(pTree,stripPhy,stripColl,pHeat,nrow=1,
                        rel_widths=c(1.42,.095,.095,1.55),align="h",axis="tb")

# compact phylogroup legend
leg <- data.frame(pg=factor(names(phylo_palette),levels=names(phylo_palette)),
                  x=seq_along(phylo_palette),y=1)
pLeg <- ggplot(leg,aes(x,y,fill=pg)) +
  geom_tile(width=.48,height=.34) +
  geom_text(aes(label=pg),y=.55,size=2.35) +
  scale_fill_manual(values=phylo_palette,guide="none") +
  xlim(.5,length(phylo_palette)+.5)+ylim(.35,1.3)+theme_void()

panelC <- plot_grid(panelCbody,pLeg,ncol=1,rel_heights=c(1,.075))

top <- plot_grid(pA,pB,nrow=1,rel_widths=c(1.72,.88),
                 labels=c("A","B"),label_size=13,label_fontface="bold",label_x=c(0,0))
final <- plot_grid(top,panelC,ncol=1,rel_heights=c(.80,1.55),
                   labels=c("","C"),label_size=13,label_fontface="bold",label_x=0)

pdfout <- file.path(OUT,"Figure_virulence_architecture_189_FINAL.pdf")
pngout <- file.path(OUT,"Figure_virulence_architecture_189_FINAL.png")

ggsave(pdfout,final,width=15.5,height=12.5,units="in",device=cairo_pdf,bg="white")
ggsave(pngout,final,width=15.5,height=12.5,units="in",dpi=600,bg="white")

cat("\nDONE\nPDF :",pdfout,"\nPNG :",pngout,
    "\nST audit :",file.path(OUT,"major_ST_clade_label_audit.tsv"),"\n")
