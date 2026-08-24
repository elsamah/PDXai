library(umap)
library(factoextra)

# data      ## from main.r
# xeva      ## from main.r

#########################
#--- 1. PCA and UMAP ----
X <- data
pca.result <- X %>% 
  dplyr::select(-mrecist) %>%
  prcomp(scale. = TRUE)
umap.result <- X %>% 
  dplyr::select(-mrecist) %>%
  umap(., n_neighbors=30, min_dist=0.4)

factoextra::fviz_pca_ind(pca.result,
                         # Color and group by the 'groups' vector
                         col.ind = dplyr::pull(X, mrecist),
                         palette = "jco", # A color palette
                         addEllipses = TRUE, # Add concentration ellipses around groups
                         legend.title = "Classification",
                         repel = TRUE # Avoid text overlapping
) +
  ggtitle("PCA Plot of Samples by Classification")

umap_plot_data <- as.data.frame(umap.result$layout) %>%
  magrittr::set_colnames(c("UMAP1", "UMAP2")) %>%
  dplyr::mutate(class = X$mrecist) %>%
  ggplot(., aes(x = UMAP1, y = UMAP2, color = class)) +
  geom_point(size = 3) +
  theme_minimal() +
  theme(legend.position = "bottom")
umap_plot_data


###############################################
#--- 2. Xeva select the drug-patient pairs ----
## Selects likely cases of CR, PR, SD, and PD based on best.response for 
## manual inspection and annotation
seed <- 1234
all_drugs <- xeva@drug$drug.id
drugs <- sample(all_drugs,size = 100, replace=T)

X <- xeva@sensitivity$batch %>% 
  dplyr::filter(!is.na(abc))

fail.idx <- NA
res <- sapply(seq_len(nrow(X)), function(idx){
  fail.idx <<- idx
  spl <- strsplit(X$batch.name[idx], split="\\.")[[1]]
  drug <- paste(spl[-1], collapse=".")
  patient_id <- spl[1]
  dat <- getExperiment(object=xeva, 
                       patient.id=patient_id, 
                       # batch=bpid['batch'],
                       drug=drug, control.name='untreated')$batch %>%
    dplyr::mutate(drug.name = drug,
                  patient_id = patient_id)
  dattrx <- dat %>% 
    dplyr::filter(exp.type == 'treatment') 
  mr  <- Xeva::mRECIST(time=dattrx$time, volume = dattrx$mean, return.detail = T)
  return(c("patient_id"=patient_id, "drug"=drug, "best.response"=mr$best.response))
})
res <- as.data.frame(t(res))

res_ord <- res %>% 
  dplyr::filter(!is.na(best.response)) %>%
  dplyr::mutate(best.response = as.numeric(best.response)) %>% 
  arrange(best.response)
breaks <- quantile(res_ord$best.response, seq(0, 1, by=0.1))
res_ord$cuts <- cut(res_ord$best.response, breaks = breaks, include.lowest = T)

n.sampled <- c(rep(50, 2), rep(40, 2), rep(30, 6))
res_sampled <- split(res_ord, f=res_ord$cuts) 

set.seed(seed)
res_sampled_assembled <- lapply(seq_along(res_sampled), function(res_idx){
  i <- res_sampled[[res_idx]]
  i[sample(1:nrow(i), size=n.sampled[res_idx]),]
})  %>% do.call(rbind, .)

set.seed(seed)
res_randomized_actual <- res_sampled_assembled[sample(1:nrow(res_sampled_assembled), size=nrow(res_sampled_assembled), replace = F),]
res_randomized <- res_randomized_actual %>%
  dplyr::select(patient_id, drug)

saveRDS(res_randomized_actual, file="~/Desktop/xeva_randomized_actual.rds")
saveRDS(res_randomized, file="~/Desktop/xeva_randomized.rds")


## Expanded CR/PR
set.seed(seed)
tmp <- res_randomized %>% 
  dplyr::mutate(id = paste(patient_id, drug, sep="."))
res_expanded_actual <- lapply(res_sampled[1:3], function(i){
  X <- i %>% 
    dplyr::mutate(id = paste(patient_id, drug, sep=".")) %>%
    dplyr::filter(!id %in% tmp$id)
  X[sample(1:nrow(X), size=80),] %>%
    dplyr::select(-id)
}) %>% do.call(rbind, .)

set.seed(seed)
random_idx <- sample(1:nrow(res_expanded_actual), size=nrow(res_expanded_actual), replace = F)
res_expanded_actual <- res_expanded_actual[random_idx,] 
res_expanded <- res_expanded_actual %>%
  dplyr::select(patient_id, drug)
saveRDS(res_expanded_actual, file="~/Desktop/xeva_expanded_actual.rds")
saveRDS(res_expanded, file="~/Desktop/xeva_expanded.rds")



#### Assemble training dataset ####
res_annotated <- openxlsx::read.xlsx("~/Downloads/randomized2_Xeva.xlsx")
random_idx <- sample(c(1:nrow(res_annotated)), size = nrow(res_annotated), replace = F)
res_annotated <- res_annotated[random_idx,]
resanno_spl <- split(res_annotated, f=res_annotated$Response) 
min_n <- min(sapply(resanno_spl, nrow))
resanno <- lapply(resanno_spl, function(i) head(i, n=min_n)) %>%
  do.call(rbind, .)
resanno <- res_annotated %>%
  dplyr::filter(!is.na(Response))
write.table(resanno, file="~/git/PDXai/balanced_training_ids.csv",
            sep=",", quote = F, row.names = F, col.names = T)

###3 Done
# drug <- res_ord[1,]$drug
idx <- 1
ggs <- apply(res_sampled, 1, function(rowi){
  drug <- rowi['drug']
  patient_id <- rowi['patient_id']
  Xeva::plotPDX(xeva, drug = drug, 
                vol.normal = FALSE, 
                # model.id = model.id,
                #control.col = "#a6611a",
                #treatment.col = "#018571", 
                major.line.size = 1, 
                patient.id =patient_id,
                control.name = control_name,
                max.time = 60, 
                SE.plot = "ribbon",
                title = paste0(patient_id, ".", drug)) + 
    theme(legend.position = "none")
  
}) 


pdf("~/Desktop/xeva.pdf", width = 16, height = 16)
cowplot::plot_grid(plotlist=ggs)
dev.off()



