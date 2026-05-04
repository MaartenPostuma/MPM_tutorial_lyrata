rm(list=ls())
library(ggplot2)
library(popbio)
#This is the code used to generate the vital rates from the rawData.
 
vitalRates<-data.frame() #First we make an empty data.frame to store everything

for(visit in c("2005-2007","2022-2025")){ #We then loop over the two visits.
rawData<-read.csv("https://raw.githubusercontent.com/MaartenPostuma/MPM_tutorial_lyrata/refs/heads/main/data/rawDataInclEnv.csv") #Load the rawData
popRates<-rbind(read.csv("https://raw.githubusercontent.com/MaartenPostuma/MPM_tutorial_lyrata/refs/heads/main/data/populationRates2022-2025Pop.csv"),read.csv("https://raw.githubusercontent.com/MaartenPostuma/MPM_tutorial_lyrata/refs/heads/main/data/populationRates2005-2007Pop.csv")) #Load the IPM population rates to get est. rates
colnames(popRates)[1]<-"population"  #Consequent use of camelScript
rawData<-rawData[rawData$visit==visit,] #Subset the rawData based on the visit
popRates<-popRates[popRates$visit==visit,]



rawData$startSizeClass<-cut(log(rawData$StartBiomassIndex),c(-2,2,3,4,5,max(log(rawData$StartBiomassIndex),na.rm=T))) #Create size classes
rawData$startSizeClass<-factor(rawData$startSizeClass,levels=levels(rawData$startSizeClass),labels=c("1","2","3","4","5")) #Create size classes



rawData$endSizeClass<-cut(log(rawData$EndBiomassIndex),c(-2,2,3,4,5,max(log(rawData$EndBiomassIndex),na.rm=T)))
rawData$endSizeClass<-factor(rawData$endSizeClass,levels=levels(rawData$endSizeClass),labels=c("1","2","3",4,5))

#Determine which size class transition took place
rawData$sizeClassTransition<-paste0(rawData$startSizeClass,"_",rawData$endSizeClass)
#Subset growth data
growthData<-rawData[!is.na(rawData$startSizeClass)&!is.na(rawData$endSizeClass),]
#aggregate total transitions
totalTransitions<-aggregate(sizeClassTransition~population*season*startSizeClass,growthData,length)
colnames(totalTransitions)[4]<-"total"
growthsVital<-merge(totalTransitions,aggregate(StartBiomassIndex~population*season*sizeClassTransition*startSizeClass*endSizeClass,growthData,length),by=c("population","season","startSizeClass")) #Merge this with per size class transition
growthsVital$growth<-growthsVital$StartBiomassIndex/growthsVital$total #Divide the number of values in each size class by the total number of plants that grew
#Plot it for fun
ggplot(growthsVital,aes(x=startSizeClass,y=endSizeClass,label=round(growth,2)))+
  geom_label()+
  facet_grid(season~Pop)+
  theme_bw()

#Make survival data
survData<-rawData[!is.na(rawData$startSizeClass)&!is.na(rawData$Survived),]
totalTransitions<-aggregate(Survived~population*season*startSizeClass,survData,length)
colnames(totalTransitions)[4]<-"total" #Total number of plants in each start size class
#plants that survived in each start size class/by total number in each start size class
survVital<-merge(totalTransitions,aggregate(Survived~population*season*startSizeClass,survData,sum),by=c("population","season","startSizeClass"))

survVital$Survival<-survVital$Survived/survVital$total

#Plot for fun
ggplot(survVital,aes(x=startSizeClass,y=1,label=round(Survival,2)))+
  geom_label()+
  facet_grid(season~Pop)+
  theme_bw()

#New plants
newPlant<-rawData[!is.na(rawData$endSizeClass)&!is.na(rawData$NewPlant)&rawData$NewPlant==T,]

#total number of new plants
totalTransitions<-aggregate(NewPlant~population*season,newPlant,length)
colnames(totalTransitions)[3]<-"total"
#number of new plants in each end size class
newPlantVital<-merge(totalTransitions,aggregate(NewPlant~population*season*endSizeClass,newPlant,sum),by=c("population","season"))

newPlantVital$NewPlantSize<-newPlantVital$NewPlant/newPlantVital$total
#plot it for fun
ggplot(newPlantVital,aes(y=endSizeClass,x=1,label=round(NewPlantSize,2)))+
  geom_label()+
  facet_grid(season~Pop)+
  theme_bw()


#plants that produced seed. 
seedProd<-rawData[!is.na(rawData$startSizeClass)&!is.na(rawData$endSizeClass),]
seedProd$EndSeedProduction
totalTransitions<-aggregate(EndSeedProduction/3~population*season*startSizeClass,seedProd,length) #total number of seeds produced for each start size class 
#we divide by 3 beacuse there are 3 summer transitions in each visit
colnames(totalTransitions)[4]<-"total"
seedProdVital<-merge(totalTransitions,aggregate(EndSeedProduction/3~population*season*startSizeClass,seedProd,sum),by=c("population","season","startSizeClass")) #
seedProdVital$seedProd<-seedProdVital$`EndSeedProduction/3`/seedProdVital$total
# colnames(seedProdVital)[5]<-"seedProd"

#Plot for fun
ggplot(seedProdVital,aes(y=startSizeClass,x=startSizeClass,label=round(seedProd,0)))+
  geom_label()+
  facet_grid(season~Pop)+
  theme_bw()

#Get establishment from the popRates
summerEst<-popRates[,c("population","est.summer"),]
summerEst$season<-"summer"
colnames(summerEst)[2]<-"establishment"
winterEst<-popRates[,c("population","est.winter"),]
winterEst$season<-"winter"
colnames(winterEst)[2]<-"establishment"
establishmentRates<-rbind(summerEst,winterEst)
#Then we made all the matrices to see if they were any good. (Same as in the exercise)
matList<-list()
for(pop in unique(establishmentRates$pop)){
estP<-establishmentRates[establishmentRates$pop==pop,]
newP<-newPlantVital[newPlantVital$pop==pop,]
growP<-growthsVital[growthsVital$pop==pop,]
survP<-survVital[survVital$pop==pop,]
seedP<-seedProdVital[seedProdVital$pop==pop,]

seedToSeed<-popRates$s.sdbk.1to2[popRates$pop==pop]

sumMat<-matrix(nrow=6,ncol=6)
colnames(sumMat)<-row.names(sumMat)<-c("seeds",1,2,3,4,5)
sumMat[1,1]<-seedToSeed
i<-1
j<-1
for(i in 1:5){

seedTemp<-estP$establishment[estP$season=="summer"]*newP$NewPlantSize[newP$season=="summer"&newP$endSizeClass==i]
if(length(seedTemp)==0){
  seedTemp<-0}
sumMat[i+1,1]<-seedTemp
repr<-survP$Survival[survP$season=="summer"&survP$startSizeClass==i]*seedP$seedProd[seedP$season=="summer"&seedP$startSizeClass==i]
if(length(repr)==0){
  repr<-0
}
sumMat[1,i+1]<-repr
for(j in 1:5){
  SxG<-survP$Survival[survP$season=="summer"&survP$startSizeClass==i]*growP$growth[growP$season=="summer"&growP$startSizeClass==i&growP$endSizeClass==j]
if(length(SxG)==0){
  SxG<-0
}
sumMat[j+1,i+1]<-SxG
}
}
matList[[pop]][["summer"]]<-sumMat

#Then we combined all different vital rate data frames in to one big data frame containing everything with only the necessary columns, with names that we like
growPSum<-growP[,c("population","season","startSizeClass","endSizeClass","growth")]
growPSum$vital<-"growth"
colnames(growPSum)[5]<-"value"
survPSum<-survP[,c("population","season","startSizeClass","Survival")]
survPSum$endSizeClass<-survPSum$startSizeClass
survPSum$vital<-"survival"
colnames(survPSum)[4]<-"value"
seedPSum<-seedP[,c("population","season","startSizeClass","seedProd")]
seedPSum$endSizeClass<-"seed"
seedPSum$vital<-"seedProduction"
colnames(seedPSum)[4]<-"value"
newPSum<-newP[,c("population","season","endSizeClass","NewPlantSize")]
newPSum$vital<-"newPlants"
newPSum$startSizeClass<-"seed"
colnames(newPSum)[4]<-"value"
rbind(growPSum,survPSum,seedPSum,newPSum)
estPSum<-estP
colnames(estPSum)[2]<-"value"
estPSum$startSizeClass<-"seed"
estPSum$endSizeClass<-"plant"
estPSum$vital<-"establishment"
seedSeed<-estPSum[1,]
seedSeed[,c(2,4,5,6)]<-c(seedToSeed,"seed","seed","seedbank")
vitalRates<-rbind(vitalRates,rbind(growPSum,survPSum,seedPSum,newPSum,estPSum,seedSeed))
}
}
vitalRates$visit<-"2005-2007"
vitalRates$visit[496:nrow(vitalRates)]<-"2022-2025"
#write the data frame.
vitalRates$population<-factor(vitalRates$population,levels=unique(vitalRates$population),labels=c("Helin","Smadalen","Spiterstulen","Bovra","Hjelle","Ardal","Saebo","Laerdal"))
write.csv(vitalRates,"data/vitalRatesLyrata.csv",row.names=F)
