#####
library(edgeR)
DGElist <- DGEList(counts = mouse.igg,group = coldata$condition)
keep <- filterByExpr(DGElist)
DGElist <- DGElist[keep,,keep.lib.sizes = FALSE]
DGElist <- calcNormFactors(DGElist)
design <- model.matrix(~coldata$condition)
DGElist <- estimateDisp(DGElist,design)
fit <- glmFit(DGElist,design)
lrt <- glmLRT(fit,coef=2)
topTags(lrt)
results <- as.data.frame(topTags(lrt,n = nrow(DGElist$counts)))
head(results)
results$logFC=-results$logFC
results$change = as.factor(ifelse(results$FDR < 0.05 & abs(results$logFC) >= 0.5, 
                                  ifelse(results$logFC> 0.5 ,'UP','DOWN'),'NOT'))
table(results$change)

deg=results
save(deg,file='bulk.deg.Rdata')


deg_result <- deg %>%  
  dplyr::mutate(rank = -1 * rank(logFC, ties.method= "max"))
range(deg_result$logFC)
deg_result1=subset(deg_result,change!='NOT')
deg_result_top_5 <- deg_result1 %>%  
  dplyr::filter(!is.na(symbol)) %>%  # 过滤掉符号为 NA 的基因
  dplyr::arrange(desc(logFC)) %>%  # 按 log2FoldChange 值降序排列
  dplyr::slice_head(n = 10)  # 取前 10 条
# 提取下调的 top10 基因
deg_result_tail_5 <- deg_result1 %>%  
  dplyr::filter(!is.na(symbol)) %>%  # 过滤掉符号为 NA 的基因
  dplyr::arrange(desc(logFC)) %>%  # 按 log2FoldChange 值降序排列
  dplyr::slice_tail(n = 10)  # 取后 10 条

deg_result %>%  
  ggplot() +   
  geom_point(aes(x = rank, y = logFC, color = logFC, size = -log10(FDR))) +   #,colour = "black",stroke = 0.5,shape  = 21
  
  scale_color_gradient2(low ='#2d76a7',high ='#cf4240',mid = "#ffffff", 
                        limits   = c(-4, 4),midpoint = 0, name = "log2(Fold Change)",oob = scales::squish) +   # 设置颜色渐变
  geom_hline(yintercept = 0,linetype =2) +   # 添加 y = 0 的水平参考线
  geom_vline(xintercept = -10000,linetype =2) +   # 添加 x = -150 的垂直参考线
  geom_text_repel(data = subset(deg_result, symbol %in% c('Fgfr4','Adam7','Spink8','Des','Igha','Gpnmb','Mmp12','Apod','Ly6d','Ccl8','Snca','Fcgrt','Fcgr1','Fcgr2b','C1qa','C1qb','C1qc','C4b','Klk1b27','Car3','Slxl1','Akap5','Cxcl13','Fcgrt','Fcgr1','Fcgr2b','Fcgr4','Fcgr3','Gpx3','Cyp2b19','Akr1b7','Adamts1','Tbx3','Col6a2','Cfh','Klb','Ntf3','Lrrc4c')),#'Fgfr4','Adam7','Spink8','Des','Igha','Gpnmb','Mmp12','Apod','Ly6d','Ccl8','Snca','Fcgrt','Fcgr1','Fcgr2b','C1qa','C1qb','C1qc','C4b','Klk1b27','Car3','Slxl1','Akap5','Cxcl13','Fcgrt','Fcgr1','Fcgr2b','Fcgr4','Fcgr3','Gpx3','Cyp2b19','Akr1b7','Adamts1','Tbx3','Col6a2','Cfh','Klb','Ntf3','Lrrc4c'
                  aes(x = rank + 20, y = logFC,label = symbol),
                  colour = "black",
                  size = 4,box.padding = 0.5, nudge_x = 10,                    
                  nudge_y = 0.2,segment.curvature = -0.1,                    
                  segment.ncp = 3,segment.angle = 20,                    
                  direction = "y", hjust = "left") +
  # 为上调的 top10 基因添加标签
  # geom_text_repel(data = deg_result_top_5,                 
  #                 aes(x = rank + 10, y = logFC, label = symbol),                
  #                 box.padding = 0.5, nudge_x = 10,                    
  #                 nudge_y = 0.2,segment.curvature = -0.1,                    
  #                 segment.ncp = 3,segment.angle = 20,                    
  #                 direction = "y", hjust = "left") +   
  # # 为下调的 top10 基因添加标签
  # geom_text_repel(data = deg_result_tail_5,                 
  #                 aes(x = rank + 10, y = logFC, label = symbol),                  
  #                 box.padding = 0.5,nudge_x = 10,nudge_y = -0.2,                    
  #                 segment.curvature = -0.1,segment.ncp = 3,                    
  #                 segment.angle = 20,direction = "y", hjust = "right") +   
  scale_size(range = c(2,8), name = "-log10Padj") +   # 设置点大小的范围和名称
  labs(x = "Rank of differentially expressed genes",       # 设置 x 轴标签
       y = "log2FoldChange") +   # 设置 y 轴标签
  theme_bw() +   # 使用简洁的白色背景主题
  theme(   
    legend.background = element_roundrect(color = "#808080",linetype = 1),   # 设置图例背景样式
    axis.text = element_text(color = "#000000", size = 12.5),   # 设置坐标轴文本样式
    axis.title = element_text(color = "#000000", size = 15)   # 设置坐标轴标题样式
  )

library(networkD3)
library(dplyr)
library(tidyr)
library(stringr)
library(tibble)
links<- data.frame(
  source=fig1_u_go$spe,
  target=fig1_u_go$Pathway.Name
)
links$value=1
head(links)
nodes<- data.frame(name = c(as.character(links$source),
                            as.character(links$target)) %>% unique()) #unique閸樺鍣?
head(nodes)

links$IDsource <- match(links$source, nodes$name) -1 #ID韫囧懘銆忔禒?0瀵偓婵鍌ㄥ鏇礉閹碘偓娴犮儳绮烘稉鈧崙蹇撳箵1
links$IDtarget <- match(links$target, nodes$name) -1
head(links)
p<- sankeyNetwork(Links = links, #閸氼偅婀乶odes(閸楃ource閸滃arget)鏉╃偞甯存穱鈩冧紖閸滃瘉alue閸婅偐娈戦弫鐗堝祦濡??
                  Nodes= nodes, #閸氼偅婀乶odes鐏炵偞鈧呮畱閺佺増宓佸?
                  Source= "IDsource", #sourceID
                  Target= "IDtarget", #targetID
                  Value= "value",
                  NodeID= "name",
                  sinksRight= T) #鐢啫鐨甸崐纭风礉閼汇儰璐烼閿涘苯鍨亸鍡樻付閸氬簼绔存稉顏囧Ν閻愬湱些閸斻劌鍩岀紒妯烘禈閻ㄥ嫬褰告潏鍦櫕
p

