####################################################################################################
### This script generates simulated data, and fits the proposed algorithm to the simulated data. ##
####################################################################################################

####################################################### beginning: array job setting #######################################################

task_id_string <- Sys.getenv("SLURM_ARRAY_TASK_ID")
task_id <- as.numeric(task_id_string)

n_size<- c(10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 150, 200, 250)
sim_vec<- 1:100 # consider 10/100 different simulated datasets

para_matrix<- matrix(0,
                     nrow = length(n_size)*length(sim_vec),
                     ncol = 2)
row_index<- 0

for (n_size_iter in n_size){
 for (sim_iter in sim_vec){

    row_index<- row_index + 1

    para_matrix[row_index, 1]<- n_size_iter
    para_matrix[row_index, 2]<- sim_iter

  }
}

n<- as.numeric(para_matrix[task_id, 1])
sim_index<- as.numeric(para_matrix[task_id, 2])

print(paste0("This is the sample size under consideration: ", n))
print(paste0("This is the simulation index under consideration: ", sim_index))
####################################################### ending: array job setting #######################################################

####################################################### beginning: data generation for different sizes of n #######################################################

# set seed for reproducbility
set.seed(sim_index) # this would guarantee the dataset used for StEM and MCEM are the same

# constants
p<- 100
k<- 4

# training data + test data
q<- 8
num_time_test<- 2
num_time_all<- (q + num_time_test)

sparsity_e<- 0.1*p
sparsity_f<- 0.9*p

a_full<- c(0.0, 5.0, 12.0, 45.5, 53.0, 60.0, 69.5, 77.0, 84.0, 93.5)
a_train<- a_full[(1:q)]
a_test<- a_full[(q+1):(q+num_time_test)]

# for all data
h3n2_data_all<- list()
list_temp <- vector("list", k)
for (list_index in 1:k){
  list_temp[[list_index]]<- a_full
}
h3n2_data_all$input<- list_temp

# for training data
h3n2_data<- list()
list_temp <- vector("list", k)
for (list_index in 1:k){
  list_temp[[list_index]]<- a_train
}
h3n2_data$input<- list_temp

# for testing data
h3n2_data_test<- list()
list_temp <- vector("list", k)
for (list_index in 1:k){
  list_temp[[list_index]]<- a_test
}
h3n2_data_test$input<- list_temp

# load the source of covariance matrix
load("~/generated_real_data.RData")

# generate real data
real_y<- array(0,dim=c(num_time_all, k, n)) # time_all*k*n

# for small sd + correlated factors (already tried)
sigma_y_init_truth<- GPFDA::mgpCovMat(Data=h3n2_data_all, hp=final_gp_hp_truth)

# if(mean_zero){

#  print("This is generating zero mean functions!")

  for (n_index in 1:n){

    temp_vec<- mvtnorm::rmvnorm(1, mean=rep(0,
                                times=(num_time_all*k)), # first factor at all times, second factor at all times...
                                sigma= sigma_y_init_truth)


    real_y[,,n_index]<- temp_vec
  }
# } else {
#
#   print("This is generating non-zero mean functions!")
#
#   for (n_index in 1:n){
#
#     temp_vec<- mvtnorm::rmvnorm(1, mean = rep(c(0.1, 0.2, 0.3, 0.4), each = num_time_all), # first factor at all times, second factor at all times...
#                                 sigma= sigma_y_init_truth)
#
#     real_y[,,n_index]<- temp_vec
#   }
# }

real_a<- matrix(rnorm((p*k), mean = 4, sd = 1), nrow=p, ncol=k) # loading ranges from 2 to 5 (if loaded on one factor)

pai_init<- rbeta(1, sparsity_e, sparsity_f) # for the same chain, initial values for different pi is the same

real_z<- matrix(0, nrow = p, ncol = k)

for (k_index in 1:k){
  real_z[,k_index]<- as.integer(purrr::rbernoulli(p, pai_init))
}

real_l<- real_a*real_z

# subject-gene mean
gene_mean<- runif(p, 4, 16) # gene's mean ranges from 4~16
gene_person_mean<- matrix(0, nrow = p, ncol =n)

for (gene_index in 1:p){
  gene_person_mean[gene_index, ]<- rnorm(n, mean = gene_mean[gene_index], sd = 0.5)
}

# random error: noise ranges from -1 to 1
real_e<- array(0, dim = c(p,num_time_all,n))
real_e_sd<- 0.5

for (person_index in 1:n){
  real_e[,,person_index]<-
    matrix(rnorm(n=(p*num_time_all), mean = 0, sd=real_e_sd),
           nrow= p,
           ncol= num_time_all)
}

# construct x: for each person at each time point, the expression of biomarker is the sum of subject-gene mean, y's expression, and random noise
observed_x<- array(0, dim = c(p,num_time_all,n))

for (person_index in 1:n){
  for (time_index in 1:num_time_all){
    observed_x[,time_index,person_index]<-
      gene_person_mean[,person_index]+
      (real_l%*%(real_y[time_index,,person_index])) +
      real_e[,time_index,person_index]
  }
}

# all data split into training data and test data
observed_x_train<- observed_x[,(1:q),] # p*q*n
observed_x_pred<- observed_x[,((q+1):(q+num_time_test)),]

observed_x_pred_reformat<- array(0, dim = c(n, p, num_time_test))
for (person_index in 1:n){
  observed_x_pred_reformat[person_index,,]<- observed_x_pred[,,person_index]
}

####################################################### end: data generation for different sizes of n #######################################################

######################################################## beginning: prepare results for using BFRM to generate initials ########################################################

observed_x_train_regular_bfrm<- matrix(0, nrow = p, ncol = (n*q))

observed_x_train_regular_bfrm_center_within_individual<- matrix(0, nrow = p, ncol = (n*q))

obs_time_num<- rep(q, times = n)

gene_individual_mean_est<- matrix(0, nrow = p, ncol = n)

col_person_index<- list()

for (gene_index in 1:p){

  col_start_index<- 0

  for (person_index in 1:n){

    observed_x_train_regular_bfrm[gene_index, ((col_start_index+1):(col_start_index + obs_time_num[person_index]))]<- observed_x_train[gene_index,,person_index]

    # center within individual

    gene_individual_mean_est[gene_index, person_index]<- mean(observed_x_train_regular_bfrm[gene_index, ((col_start_index+1):(col_start_index + obs_time_num[person_index]))])

    observed_x_train_regular_bfrm_center_within_individual[gene_index, ((col_start_index+1):(col_start_index + obs_time_num[person_index]))]<-
      observed_x_train_regular_bfrm[gene_index, ((col_start_index+1):(col_start_index + obs_time_num[person_index]))] - gene_individual_mean_est[gene_index, person_index]

    if (gene_index == 1){
      col_person_index[[person_index]]<- ((col_start_index+1):(col_start_index + obs_time_num[person_index]))
    }

    # restarting index for the next person
    col_start_index<- col_start_index +  obs_time_num[person_index]

  }
}

# write for bfrm initials
write.table(observed_x_train_regular_bfrm_center_within_individual,
            file = paste0("~/stem_sim/regular_data_n_diff/initials/sim_",n, "/observed_x_train_regular_bfrm_center_within_individual.txt"),
            row.names = FALSE,
            col.names = FALSE)
######################################################## end: prepare results for using BFRM to generate initials ############################################

########################################################### beginning: import BFRM initials ###########################################################
regression_matrix<- read.delim("mA.txt",header = FALSE) # this is only a, need to combine this with mPostPib.txt (z) to obtain the final factor loading matrix
regression_matrix<- regression_matrix[,-(k+1)]
regression_matrix<- as.matrix(regression_matrix)

cont_matrix<- read.delim("mPostPib.txt",header = FALSE)
cont_matrix<- cont_matrix[,-(k+1)]
cont_matrix<- as.matrix(cont_matrix)

binary_matrix<- cont_matrix

# turn the above posterior probability matrix into a binary matrix z
for (i in 1:nrow(binary_matrix)){
  for (j in 1:ncol(binary_matrix)){
    #if (cont_matrix[i,j]>0.5){
    if (cont_matrix[i,j]>0.99){
      binary_matrix[i,j]<- 1
    } else {
      binary_matrix[i,j]<- 0
    }
  }
}

# latent factor scores
latent_factor_score<- read.delim("mF.txt", header = FALSE)
latent_factor_score<- latent_factor_score[,-((n*q)+1)]

# regression variance
regression_variance<- read.delim("mPsi.txt",header = FALSE) # variance in the regression model
regression_variance<- regression_variance[,-(p+1)]
regression_variance<- as.numeric(regression_variance)

phi_init = regression_variance
a_init = regression_matrix
z_init = binary_matrix
y_init = latent_factor_score 

########################################################### end: import BFRM initials ###########################################################

####################################################### beginning: run the algorithm #######################################################
library(DGP4LCF)

# create objects that are needed in the function
obs_time_num<- rep(q, times = n)
obs_time_index<- list()
a_person<- list()
col_person_index<- list()
observed_x_train_regular_8<- list()

for (person_index in 1:n){
  obs_time_index[[person_index]]<- (1:q)
  a_person[[person_index]]<- sim_fcs_truth$a_full[(1:q)]
  col_person_index[[person_index]]<- ((person_index-1)*q + 1):(person_index*q)
  observed_x_train_regular_8[[person_index]]<- observed_x_train[,,person_index]
}

# apply the function 'mcem_parameter_setup'

 mcem_parameter_setup_result<- mcem_parameter_setup(p = 100,
                                                    k = 4,
                                                    n = n,
                                                    q = 8,
                                                    ind_num = 20,
                                                    burn_in_prop = 0.2,
                                                    thin_step = 5,
                                                    prior_sparsity = 0.1,
                                                    em_num = 200,
                                                    obs_time_num = obs_time_num,
                                                    obs_time_index = obs_time_index,
                                                    a_person = a_person,
                                                    col_person_index = col_person_index,
                                                    y_init = y_init,
                                                    a_init = a_init,
                                                    z_init =  z_init,
                                                    phi_init = phi_init,
                                                    a_full = sim_fcs_truth$a_full,
                                                    train_index = (1:8),
                                                    x = observed_x_train_regular_8,
                                                    model_dgp = TRUE)

start_time<- Sys.time()
print(start_time)

stem_algorithm_result<-
     stem_algorithm(ind_x = TRUE,
                    ipt_x = FALSE,
                    x = observed_x_train_regular_8,
                    missing_list = NULL,
                    missing_num = NULL,
                    mcem_parameter_setup_result = mcem_parameter_setup_result)

# calculate the computational time
end_time<- Sys.time()
print(end_time)
tot_time<- (end_time - start_time)
print(tot_time)

save(stem_algorithm_result, # each result will then be loaded for alignment
     tot_time,
     file = paste0("stem_n_",n,"_sim_index_", sim_index,".RData"))

####################################################### end: run the algorithm #######################################################
