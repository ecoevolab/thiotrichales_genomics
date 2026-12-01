# Limpiar el ambiente
rm(list=ls())

# Librerias
library(ggtree)
library(treeio)

# dibujar el arbol
tree <- read.tree("/Users/monicareyes/Desktop/Thiotrichales_bac120_IQtree/gtdbtk.treefile")
p1 <- ggtree(tree) + 
  geom_tiplab(size=2) + 
  geom_nodelab(aes(label=label), size=1.5)
p1

# guardar la imagen
ggsave("test.png", width = 5, height = 8)

# Extraer el orden de las ramas
orden <- get_taxa_name(p1) 

# guardar el orden
write.table(orden , file = "ID.txt",  row.names = FALSE, sep = ",", col.names = FALSE, quote = FALSE)

