library(Seurat)
library(dplyr)
library(ggplot2)
library(stringr)
library(DoubletFinder)
library(future)
library(RColorBrewer)
library(patchwork)
library(ggridges)
#library(SoupX)
library(cowplot)
#library(reshape)
library(reshape2)
library(ggpubr)
library(ComplexHeatmap)
library(ggrepel)
#library(scCustomize)
library(readr)
#remotes::install_github('chris-mcginnis-ucsf/DoubletFinder')
#library(DoubletFinder) 
library(future)
library(harmony)
plan("multicore", workers = 20)
options(future.globals.maxSize = Inf)
setwd('./testis/st/')

load('./testis.st.RData')
mouse.st$celltype=factor(mouse.st$celltype,levels=c('SPC','RS','ES','Sertoli','PMCs','Leydig','Plasma cell'))
table(mouse.st$celltype)
Idents(mouse.st)=mouse.st$celltype
col=c('SPC'='#87ceeb','RS'='#e23c32','ES'='#3db9d1','Sertoli'='#dda0dd',
      'Leydig'='#fbe476','Plasma cell'='#e17740','PMCs'='#a04158')#'Leydig'='#FF007F'
pdf('mouse_Spatial1.pdf',height = 40,width=120)
SpatialDimPlot(mouse.st, ncol=4,
               cols=col, alpha = 1, pt.size.factor = 1.3)
dev.off()

pdf('marker.dot.pdf',height = 4,width=4.5)
DotPlot(mouse.st,features =c('Lyar','Tspan33','Spata45','Spata46','Prm1','Tnp2',
                             'Clu','Ctsl','Acta2','Myl9','Insl3','Cyp17a1',
                             'Igkc','Jchain'),group.by='celltype',#'SGO2','CENPA',,'TFRC'
        dot.min = -6,col.min = -1,col.max = 5,dot.scale = 4,cols=c('white','#d85b2e'))+theme_ArchR(xText90 = T)
dev.off()



testis_sss_gene <- read.csv("./testis/st/testis_sss_gene.csv")
testis_sss_gene1=subset(testis_sss_gene,testis_sss_gene$Class=='Up')
gene=list(a=testis_sss_gene1$Gene)

mouse.st=AddModuleScore(mouse.st,features=gene)
threshold <- quantile(mouse.st$Cluster1, probs = 0.95, na.rm = TRUE)
# 3. 鐢熸垚閫昏緫鍚戦噺骞惰祴鏍囩
mouse.st$SSS <- ifelse(mouse.st$Cluster1 >= threshold, "SSS", "not_SSS")
table(mouse.st$SSS,mouse.st$age)


img.names <- names(mouse.st@images)

# 2. 寰幆鎻愬彇骞跺姞涓婂垏鐗囨爣绛?
all.coords <- lapply(img.names, function(nm) {
  GetTissueCoordinates(mouse.st, image = nm) %>% 
    mutate(image = nm)
}) %>% bind_rows()

# 3. 鎸夌粏鑳? barcode 椤哄簭瀵归綈
all.coords <- all.coords[rownames(mouse.st@meta.data), ]
colnames(all.coords)=c('row','col','image')
# 4. 鍐欏洖 meta.data
mouse.st@meta.data <- cbind(mouse.st@meta.data, all.coords)

meta=mouse.st@meta.data
# 3. 鍙栧嚭鎵€鏈? SSS 涓績鍧愭爣
sss_coords <- meta %>% filter(SSS == "SSS") %>% select(col, row)

# 4. 璁＄畻姣忎釜 spot 鍒版墍鏈? SSS 涓績鐨勬渶鐭姘忚窛绂?
meta$dist2SSS <- apply(meta[, c("col","row")], 1, function(p)
  min(sqrt((sss_coords$col - p["col"])^2 + (sss_coords$row - p["row"])^2))
)

# 5. 鎶婅窛绂昏浆鎴愨€滃瘑搴︹€濃€斺€旇窛绂昏秺灏忓瘑搴﹁秺澶э紝甯哥敤楂樻柉鏍告垨 1/(d+蔚)
bandwidth <- median(meta$dist2SSS)   # 鍙墜鍔ㄨ皟
meta$SSS_density <- exp(-(meta$dist2SSS / bandwidth)^2)

# 6. 鍐欏洖 Seurat 瀵硅薄
mouse.st@meta.data <- meta
table(mouse.st$age,mouse.st$SSS)

#pdf('SSS_density.pdf',height =20,width=20)
#SpatialFeaturePlot(mouse.st, features = "SSS_density", alpha = c(0.1, 1)) +
#  theme(legend.position = "right")
#dev.off()


library(tibble)
library(purrr)
GetAllCoordinates <- function(.data) {
  .data@images %>%
    names() %>%
    unique() %>%
    map_dfr(~{
      GetTissueCoordinates(
        .data,
        image = .x,
        cols = c("row", "col"),
        scale = NULL
      ) %>%
        rownames_to_column(var = "cellid")
    })
}

#' high light spot isoheight plot
#' 
#' @import ggnewscale
#' 
#' @param .data seurat obj
#' @param density_top expressions use for filter to select the high light spot
#' @param col_bg background spot color
#' @param col_top high light spot color
#' @param col_isoheight isoheight line color
#' @param col_white_ratio white ratio in isoheight fill colors
#' @param cols_fill_isoheight isoheight fill colors
#' @param size_bg background spot size
#' @param size_top high light spot size
#' @param nrow number of rows use for facet_wrap
#' 
#' @return ggplot obj
#' 
celltype_isoheight_plot <- function(
    .data,
    density_top,
    col_bg = "gray90",
    col_top = "darkred",
    col_isoheight = "white",
    col_white_ratio = 0.2,
    cols_fill_isoheight = c(
      rep("white", round(100 * col_white_ratio)),
      colorRampPalette(brewer.pal(5, "YlOrRd")[2:5])(round(100 * (1 - col_white_ratio)))
    ),
    size_bg = 0.1,
    size_top = size_bg,
    nrow = 2
) {
  
  density_top  <- enquo(density_top)
  
  df <- .data@meta.data %>%
    rownames_to_column("cellid") %>%
    inner_join(
      GetAllCoordinates(.data)
    ) %>%
    as_tibble()
  
  xy_r <- max(df$col, df$row)
  
  p <- ggplot(mapping = aes(x = col, y = row)) +
    geom_point(
      data = df,
      color = col_bg, alpha = 0.5, size = size_bg
    )
  
  p <- p +
    ggnewscale::new_scale_fill() +
    stat_density_2d_filled(
      data = df %>% filter(!!density_top),
      mapping = aes(fill = ..ndensity.., alpha = ..ndensity.. ),
      geom = "raster", contour = F
    ) +
    scale_fill_gradientn(colours = cols_fill_isoheight) +
    ggnewscale::new_scale_fill() +
    geom_density_2d(
      data = df %>% filter(!!density_top),
      color = col_isoheight,
      contour_var	= "ndensity",
      show.legend = T
    )
  
  p <- p +
    geom_point(
      data = df %>% filter(!!density_top),
      color = col_top, alpha = 0.5, size = size_top
    )
  
  p <- p +
    scale_y_reverse() +
    NoAxes() +
    coord_fixed(ratio = 1, xlim = c(1, xy_r), ylim = c(1, xy_r)) +
    theme(
      aspect.ratio = 1,
      panel.background = element_blank(),
      strip.background = element_blank()
    ) +
    facet_wrap(vars(sample), nrow = nrow)
}

celltype_isoheight_plot(mouse.st,SSS=='SSS')
ggsave('SSS_density.pdf',width=20,height=20)






gene=list(sen=sen$GeneList,
          inf=inf$GeneList,
          sasp=sasp$GeneList,
          ig=ig$GeneList,
          ig_downstream=ig_downstream$GeneList)
mouse.st <- AddModuleScore(
  object = mouse.st,
  features = gene,
  name = c('sen','inf','sasp','ig','ig_downstream')
)
meta=mouse.st@meta.data

ggplot(meta, aes(x = inf, y = SSS, fill = SSS)) +
  geom_density_ridges(alpha = 0.7, scale = 0.9,quantile_lines = TRUE,na.rm=TRUE,
                      vline_linetype=2,vline_color='black',
                      quantile_fun=function(x,...)mean(x)) +  theme_ridges()+ # alpha=閫忔槑搴︼紝scale=宄伴珮姣斾緥
  scale_fill_brewer(palette = "Set3") +  # 閰嶈壊鏂规
  labs(
    x = "INF",
    y = "SSS",
    #title = "Clu Expression Distribution Across Cell Types"
  ) +
  ggpubr::stat_compare_means(comparisons = list(c("SSS", "not_SSS")),
                             label.size=0.1,bracket.size = 0.1,size=2.5, label = "p.signif")+ #, c("femur_Y", "femur_O")
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    legend.position = "none"  # 鍒嗙粍涓巠杞翠竴鑷达紝鍙殣钘忓浘渚?
  )
ggplot(meta, aes(x = age, y = score , fill = age)) +
  geom_violin(position = position_dodge(0.8), alpha = 0.6, trim = FALSE) +
  geom_boxplot(position = position_dodge(0.8), width = 0.3, 
               outlier.shape = NA, alpha = 0.8) +
  scale_fill_manual(values = c("Young" = "#00AFBB", "Old" = "#FC4E07")) +
  stat_compare_means(aes(group = age), method = "wilcox.test", 
                     label = "p.signif", label.y.npc = "top") +
  labs(x = "Cell Type", y = "Pathway Score", fill = "Age Group") +
  theme_bw() + ylim(0,0.15)+
  theme(axis.text.x = element_text(angle = 0, hjust = 1))