####################################################################################################
### This script visualizes the simulation results, generating Figure 2 in the manuscript. ##########
####################################################################################################

library(ggplot2)

########################################## begin: for n from 10 to 250 ################################
############################################# stem #############################################
load("~/stem_result_matrix.RData")
stem_result_matrix<- as.data.frame(stem_result_matrix)
stem_result_matrix$`sample size`<- as.factor(stem_result_matrix$`sample size`)

stem_comp <- ggplot(stem_result_matrix, aes(x=`sample size`, y=`time`)) +
  # geom_boxplot() +
  geom_boxplot(coef = NULL) +
  labs(title = "Computational time of StEM across 100 simulated datasets", y = "Time (min)", x = "Sample size")+
  theme(plot.title = element_text(hjust=0.5),
        axis.text=element_text(size=12),
        axis.title=element_text(size=14),
        legend.text = element_text(size = 16),
        legend.title = element_text(size = 16))
stem_comp

stem_stats <- ggplot(stem_result_matrix, aes(x=`sample size`, y=`mean dif`)) +
  geom_boxplot() +
  labs(title = "Mean absolute error of StEM across 100 simulated datasets", y = "Mean absolute error", x = "Sample size")+
  theme(plot.title = element_text(hjust=0.5),
        axis.text=element_text(size=12),
        axis.title=element_text(size=14),
        legend.text = element_text(size = 16),
        legend.title = element_text(size = 16))
stem_stats

############################################# mcem #############################################
load("~/mcem_result_matrix.RData")
mcem_result_matrix<- as.data.frame(mcem_result_matrix)
mcem_result_matrix$`sample size`<- as.factor(mcem_result_matrix$`sample size`)
mcem_result_matrix$`Value of W`<- as.factor(mcem_result_matrix$`w size`)

mcem_comp <- ggplot(mcem_result_matrix, aes(x=`sample size`, y=`time`, fill = `Value of W`)) +
  # geom_boxplot() +
  geom_boxplot(coef = NULL) +
  labs(title = "Computational time of MCEM across 100 simulated datasets", y = "Time (min)", x = "Sample size")+
  theme(plot.title = element_text(hjust=0.5),
        axis.text=element_text(size=12),
        axis.title=element_text(size=14),
        legend.text = element_text(size = 16),
        legend.title = element_text(size = 16))+
  geom_hline(yintercept=2160, linetype="dashed", color = "grey")+
  annotate("text", x=5, y=2250, # col = "grey",
           label="The upper limit of the allowed computational time (36 hours).")

mcem_comp

mcem_stats <- ggplot(mcem_result_matrix, aes(x=`sample size`, y=`mean dif`, fill = `Value of W`)) +
  geom_boxplot() +
  labs(title = "Mean absolute error of MCEM across 100 simulated datasets", y = "Mean absolute error", x = "Sample size")+
  theme(plot.title = element_text(hjust=0.5),
        axis.text=element_text(size=12),
        axis.title=element_text(size=14),
        legend.text = element_text(size = 16),
        legend.title = element_text(size = 16))
mcem_stats

############################################# statistical performance: display MCEM alongside StEM #############################################
mcem_to_be_comb<- mcem_result_matrix[mcem_result_matrix$`Value of W`==5, ][,-c(3,6)]
mcem_to_be_comb$Method<- as.factor("MCEM")
stem_to_be_comb<- stem_result_matrix
stem_to_be_comb$Method<- as.factor("StEM")

all_result_matrix<- rbind(stem_to_be_comb,
                          mcem_to_be_comb)# only read results under w size = 5 but remove it when combing
all_result_matrix$m

all_stats<- ggplot(all_result_matrix, aes(x=`sample size`, y=`mean dif`, fill = `Method`)) +
  geom_boxplot(coef = NULL) + ## coef = NULL means that whiskers extend to the minimum and the maximum
  # geom_boxplot() +
  labs(title = "Comparison of statistical performance between StEM and MCEM across 100 simulated datasets", y = "Mean absolute difference", x = "Sample size")+
  theme(plot.title = element_text(hjust=0.5),
        axis.text=element_text(size=12),
        axis.title=element_text(size=14),
        legend.text = element_text(size = 16),
        legend.title = element_text(size = 16))

all_stats

############################################# all results on the same figure #############################################
library("cowplot")
ggdraw() +
  draw_plot(stem_comp, x = 0, y = .5, width = .5, height = .5) +
  draw_plot(mcem_comp, x = .5, y = .5, width = .5, height = .5) +
  draw_plot(all_stats, x = 0, y = 0, width = 1, height = 0.5) +
  draw_plot_label(label = c("A", "B", "C"), size = 15,
                  x = c(0, 0.5, 0), y = c(1, 1, 0.5))

############################################### end: for n from 10 to 250 ##################################################
