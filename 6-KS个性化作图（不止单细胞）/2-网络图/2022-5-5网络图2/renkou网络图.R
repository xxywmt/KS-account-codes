library(tidyverse)
library(igraph)
library(ggraph)
library(ggplot2)

#创建数据
setwd("E:/生物信息学/R绘制网络图")
df <- read.csv("人口.csv", header = T, row.names = 1)
#---------------------------------------------------------------


top_pro_per_city <- df %>%
  filter(city %in% df$city,pro %in% df$pro) %>%
  arrange(city, desc(population)) %>%
  group_by(city) %>%
  mutate(main = row_number() == 1, total_population = sum(population)) %>%
  ungroup() %>%
  select(pro, city, population, total_population, main)


(top_pro <- top_pro_per_city %>%
    pull(pro) %>%
    unique %>%
    sort)
#定义通路颜色
top_pro_colors <- c(
  '#efb306',
  '#e8351e',
  '#852f88',
  '#4e54ac',
  '#0f8096',
  '#7db954',
  '#17a769')

names(top_pro_colors) <- c(
  "Chongqing",
  "Gansu",
  "Ningxia",
  "Qinghai",
  "Sichuan",
  "Xinjiang",
  "Xizang")


#定义边缘
edges1 <- top_pro_per_city %>%
  transmute(from = pro, to = city, total_population = population, main)

edges2 <- top_pro_per_city %>%
  count(pro, wt = population, name = 'total_population') %>%
  transmute(from = '',to = pro,total_population,main = TRUE)

edges <- bind_rows(edges1, edges2)


###############################################

vertices1 <- top_pro_per_city %>%
  filter(main) %>%
  transmute(node = city, pro, total_population, level = 1)

vertices2 <- edges2 %>%
  transmute(node = to, pro = to, total_population, level = 2)

vertices3 <- tibble(node = '', pro = NA, total_population = 0, level = 3)


vertices <- bind_rows(vertices1, vertices2, vertices3) %>%
  mutate(radius = total_population**(1.8), 
         pro = factor(pro, names(top_pro_colors))) %>%
  arrange(level, pro, node)



graph <- graph_from_data_frame(edges, vertices = vertices)

layout <- create_layout(graph, layout = 'circle')


outer_circle <- layout %>%
  filter(level == 1) %>%
  mutate(pro = factor(pro, names(top_pro_colors))) %>%
  arrange(pro, desc(name)) %>%
  mutate(
    x = cos((row_number() - 1) / 89 * 2 * pi),
    y = sin((row_number() - 1) / 89 * 2 * pi)
  )



# 设置通路节点坐标----------------------------------
angles <- c(0,45, 90, 129, 180, 220, 270, 300)
radii <- c(0.8,0.4, 0.65,0.7,0.5, 0.4,0.2, 0)
centers <- tibble(
  x = radii * cos(angles / 180 * pi),
  y = radii * sin(angles / 180 * pi)
)
inner_circle <- bind_cols(centers, select(filter(layout, level != 1), -x, -y))

layout[] <- bind_rows(outer_circle, inner_circle) %>%
  arrange(.ggraph.index)


############################################
#作图
ggraph(layout) +
  geom_edge_diagonal(aes(edge_color = node1.pro, edge_alpha = as.factor(main)),
                     edge_width = 0.8, show.legend = FALSE) +
  geom_node_point(aes(size = radius, color = pro),
                  alpha = 0.6, show.legend = FALSE) +
  geom_node_text(aes(x = 1.0175 * x, y = 1.0175 * y,label = name,
                     angle = -((-node_angle(x, y) + 90) %% 180) + 90,
                     filter = !(name %in% top_pro)),size = 3, 
                 hjust = 'outward', family = 'Arial') +
  geom_node_text(aes(x = x,y = y,label = name,
                     filter = name %in% top_pro),
                 size = 6, hjust = 0.5, family = 'Arial') +
  scale_edge_color_manual(values = top_pro_colors) +
  scale_color_manual(values = top_pro_colors) +
  scale_size_area(max_size = 50) +
  scale_edge_alpha_manual(values = c(0.2, 1)) +
  coord_fixed() +
  labs(title = 'Northwest population') +
  theme_void() +
  theme(text = element_text(family = 'Arial'),
        legend.position = c(0.645, 0.51),
        plot.title = element_text(face = 'bold', hjust = 0.5, size = 15, 
                                  margin = margin(t = 45, b = 3)))








