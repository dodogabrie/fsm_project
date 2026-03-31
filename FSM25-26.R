rm(list=ls(all=TRUE))
#setwd("~/Desktop/Tex/Esami/esami25-26/FSM")



#1. Black politician data in US
# The black_politicians data contains data from Broockman (2013) on a field experiment where
# the author sent fictional emails purportedly sent by Black people to legislators in the United States.
# The experiment sought to determine whether the effect of the email being from "out-of-district"
# (someone who can’t vote for you and so provides no extrinsic motivation to reply) would have a
# smaller effect on response rates for Black legislators than for non-Black ones, providing evidence
# of additional intrinsic motivation on the part of Black legislators to help Black people.
#https://onlinelibrary.wiley.com/doi/pdf/10.1111/ajps.12018
require(causaldata)
data("black_politicians")
head(black_politicians)


#2. Wine case study
#The dataset wine contains the results of a study of the chemical constituents
#of three varieties of grape, grown in the same region in Italy. There are 178 ob-
#  servations on 14 variables, of which one is discrete (grape variety) and the rest
#(chemical constituents) are continuous. For more information on this dataset see
#http://archive.ics.uci.edu/ml/datasets/Wine and Højsgaard et al. (2012)
require(gRbase)
data(wine)
str(wine)


#3. Flow cytometry data
#We consider the flow cytometry data of Sachs et al. (2005). 
#These data measure the abundance of 11 biochemical agents in two different conditions 
#The first of them can be considered as an observational environment, while the other is generated 
#under the intervention of a certain reagent that modifies the abundance or the action of the biochemical agents. 
#Specifically, in the second environment we consider the agent PKC is activated.
#Variable treat=0 and treat=1 represent, respectively, the observational and the intervention environment 
# flow_obs <- read_xls("obs.xls")
# flow_pkc <- read_xls("int_pkc.xls")
# data_obs <- data.frame(flow_obs)
# data_pkc <- data.frame(flow_pkc)
# flow <- rbind2(data_obs, data_pkc)
# treat <- c(rep(0,853), rep(1, 913))
# flow <- cbind(treat, flow)
# flow_data<- save(flow, file ="flow_data.RData")
load("flow_data.RData")
str(flow)









