##### Subset of each cluster
# To subset and perform new analysis on single cluster
sub_obj <- subset(object = obj_name, idents = 1)

# To subset and remove single cluster and keep the remaining clusters for new analysis
sub_obj <- subset(object = obj_name, idents = 1, invert = TRUE)

# Can also provide multiple idents using the typical R syntax "c()"
sub_obj <- subset(object = obj_name, idents = c(1, 2, 3))

# If you have renamed the clusters be sure to provide their names in quotes in the function
sub_obj <- subset(object = obj_name, idents = "Monocytes")