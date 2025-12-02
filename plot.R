

merge_data <- TrajALL_origin %>% 
  left_join(combination_map, by = c("CateG" = "GMM_Cluster"))

merge_data <- merge_data %>% rowwise() %>% 
  mutate(
    group_label = paste(
      sub("_$", ":", RiskFactor),
      c_across(all_of(RiskFactor)),
      collapse = "\n"
    )
  ) %>% 
  ungroup() %>% 
  mutate(group_label = factor(group_label, levels = sort(unique(group_label))))


unique_groups <- levels(merge_data$group_label)
num_groups <- length(unique_groups)
group_colors <- setNames(hue_pal()(num_groups), unique_groups)
line_types <- setNames(rep("solid", num_groups), unique_groups)

target_group_label <- merge_data %>% 
  filter(CateG == BaseCateG) %>% 
  pull(group_label) %>% 
  unique() %>% 
  as.character()

if (length(target_group_label) > 0) {
  line_types[target_group_label] <- "dotted"
}

plot <- ggplot() +
  geom_ribbon(data = merge_data,
              mapping = aes(
                x = DisTime,
                ymin = Pred_Lower,
                ymax = Pred_Upper,
                group = group_label,
                fill = group_label
              ),
              alpha = 0.2,
              color = NA) +
  geom_line(data = merge_data,
            mapping = aes(
              x = DisTime,
              y = Pred,
              group = group_label,
              color = group_label
              # linetype = factor(CateG)
            ),
            linewidth = 1) +
  scale_color_manual(values = group_colors) +
  scale_linetype_manual(values = line_types) +
  theme_classic() +
  theme(legend.position = "bottom")

file_path_plot <- paste0(folder_path, "\\plot_", Factor, ".png")
ggsave(file_path_plot, plot = plot, width=8, height=6, dpi=400)
    