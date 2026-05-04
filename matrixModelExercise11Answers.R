# Exercise ??? of population modeling. 
#
# If you have any questions about this exercise or about how to run this R code in RStudio, 
# please contact Eelke Jongejans (Eelke.Jongejans@ru.nl, HG01.018).
# Once you have opened this R-file in RStudio, enable 'text wrapping' by clicking through the 
# pull-down menu's: 
# 'RStudio' -> 'Tools' -> 'Global Options'-> 'Code editing' -> 'Soft-Wrap R Source Files'.
# The answers to the questions in this exercise should be entered and submitted through 
# this Google Form: http://goo.gl/forms/iohyZBBkq5
####################################################################################

# Objective: Analyse a real life data set to answer ecological questions
#
# This exercise is about Arabidopsis lyrata. The models are based on the data Philippine Vergeer and Eelke Jongejans collected in 2005-2007 and the data collected during Maarten Postuma's revisit in 2022-2025. The models have been adjusted from integral projection models to matrix projection models. (If you want to know how you can check here: https://github.com/MaartenPostuma/MPM_tutorial_lyrata)
# The model consists of two transitions per year: summer (july-august) and winter(september-june)


# First we load a data.frame which contains a column specifying the population, season, starting class, ending class, value for that vital rate, name of the vital rate and the visit
library(popdemo)
allTransitions<-read.csv("https://raw.githubusercontent.com/MaartenPostuma/MPM_tutorial_lyrata/refs/heads/main/data/vitalRatesLyrata.csv") 
season<-"winter"
pop<-"Bovra"
visit<-"2022-2025"
#Secondly we make a function to extract the data from the data.frame and convert the vital rates in to a matrix.
makeSeasonMatrix<-function(allTransitions,pop,season,visit){
  #First we subset the vital rates
  VRsub<-allTransitions[allTransitions$season==season&allTransitions$population==pop&allTransitions$visit==visit,] 
  #Then we create a new matrix
  Mat<-matrix(nrow=6,ncol=6)
  colnames(Mat)<-row.names(Mat)<-c("seeds",1,2,3,4,5)
  #If the season is winter all seeds survive 
  if(season=="winter"){Mat[1,1]<-1}else{#otherwise it is the population specific seedbank transition value
    Mat[1,1]<-VRsub$value[VRsub$vital=="seedbank"]
  }
  #We then start filling the matrix elements related to seeds 
  for(i in 1:5){ 
    #First column contains the establishment rates of the seeds
    seedTemp<-VRsub$value[VRsub$vital=="establishment"]*VRsub$value[VRsub$vital=="newPlants"&VRsub$endSizeClass==i]
    if(length(seedTemp)==0){ #If there is no value set it to 0 
      seedTemp<-0}
    Mat[i+1,1]<-seedTemp #fill in the column
    #we then fill in the reproductive values 
    if(season=="winter"){ #In winter there is no reproduction
      Mat[1,2:6]<-0
    }else{ #Otherwise reproduction is the change of surviving times the number of seed produced
      repr<-VRsub$value[VRsub$vital=="survival"&VRsub$startSizeClass==i] *
        VRsub$value[VRsub$vital=="seedProduction"&VRsub$startSizeClass==i]
      if(length(repr)==0){ #If there is no reproduction value reproduction needs to be set at 0
        repr<-0
      }
      Mat[1,i+1]<-repr #fill in the other columns
    }
    #we then do a nested for loop to fill in all the survival/growth related matrix element
    for(j in 1:5){
      SxG<-VRsub$value[VRsub$vital=="survival"&VRsub$startSizeClass==i]* #We take the chance of an individual of size class i to survive
        VRsub$value[VRsub$vital=="growth"&VRsub$startSizeClass==i&VRsub$endSizeClass==j]#And multiply it with the chance of that individual to transition into a new 
      if(length(SxG)==0){
        SxG<-0
      }
      Mat[j+1,i+1]<-SxG
    }
  }
  return(Mat)  
}

##########################################################

#The matrix model we use has 1 seed class and 5 plant size classes. These plant size classes are based on the natural logarithm of the product of the length of the longest leaf and the number of leaves.
#Class 1 = -2 to 2
#Class 2 = 2 to 3
#Class 3 = 3 to 4
#Class 4 = 4 to 5
#class 5 = 5 to 7
#Next to this there are 2 seasons: Winter and summmer
#The code below creates matrices for the summer and winter transition of the Bovra population based on the 2022-2025 visit:
BovraSumMat2022<-makeSeasonMatrix(allTransitions,pop="Bovra",season="summer",visit="2022-2025")
BovraWinMat2022<-makeSeasonMatrix(allTransitions,pop="Bovra",season="winter",visit="2022-2025")

#Q1: What is the difference between the summer and winter matrix?
#ANSWER: The winter matrix does not contain any reproduction. (Maybe summer survival is much higher)

#Q2: Calculate the population growth rate for the annual transion matrix model of the Bovra population in 2022-2025#ANSWER: 0.55
BovraMat2022<-BovraSumMat2022%*%BovraWinMat2022
Re(eigen(BovraMat2022)$value[1])

#Q3: Do the same for the period 2005-2007
#ANSWER: 0.81
BovraSumMat2005<-makeSeasonMatrix(allTransitions,pop="Bovra",season="summer",visit="2005-2007")
BovraWinMat2005<-makeSeasonMatrix(allTransitions,pop="Bovra",season="winter",visit="2005-2007")
BovraMat2005<-BovraSumMat2005%*%BovraWinMat2005
Re(eigen(BovraMat2005)$value[1])

#Q4: Which matrix elements differ most between the 2005-2007 visit and the 2022-2025 visit?
#ANSWER: seed production 
(diffMatElements<-round(BovraMat2005-BovraMat2022,5))

#Q5: Which matrix elements contributed the most to the differences in population growth rates?
#ANSWER: Survival of the largest size class
meanMat <- (BovraSumMat2005+BovraMat2022)/2
(sensMat<-sens(meanMat))  
(contribLTRE<-diffMatElements*sensMat)

sum(contribLTRE)
colSums(contribLTRE)
rowSums(contribLTRE)

#During the more recent period, the Bovra population has been hit by a flood that killed 24% of all plants independent of size class.
#Q6: How much has this flood contributed to the differences in lambda between the first (2005-2007) and second (2022-2025) visit (assuming only survival was affected)? The code below can help you to get started with this analysis.

allTransitionsAdj<-allTransitions
#We can change the vital rates using the code below where we select the population, season, visit and vital rate that we want to adjust. 
#The part of the code before the arrow selects the values that should be replaced
allTransitionsAdj<-allTransitions

allTransitionsAdj$value[allTransitionsAdj$population=="Bovra"&allTransitionsAdj$season=="winter"&allTransitionsAdj$visit=="2022-2025"&allTransitionsAdj$vital=="survival"]<-
  allTransitionsAdj$value[allTransitionsAdj$population=="Bovra"&allTransitionsAdj$season=="winter"&allTransitionsAdj$visit=="2022-2025"&allTransitionsAdj$vital=="survival"]+.24

BovraSumMat2022NoFlood<-makeSeasonMatrix(allTransitionsAdj,pop="Bovra",season="summer",visit="2022-2025")
BovraWinMat2022NoFlood<-makeSeasonMatrix(allTransitionsAdj,pop="Bovra",season="winter",visit="2022-2025")
BovraMat2022NoFlood<-BovraSumMat2022NoFlood%*%BovraWinMat2022NoFlood
Re(eigen(BovraMat2022NoFlood)$value[1])
Re(eigen(BovraMat2022)$value[1])
Re(eigen(BovraMat2005)$value[1])
#Decrease between 
obsDecrease<-Re(eigen(BovraMat2005)$value[1])-Re(eigen(BovraMat2022)$value[1])
floodEffect<-Re(eigen(BovraMat2022NoFlood)$value[1])-Re(eigen(BovraMat2022)$value[1])
(1-(obsDecrease-floodEffect)/obsDecrease)*100

