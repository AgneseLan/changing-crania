library(geomorph)
library(mvMORPH)

#load example data
data(plethodon) 
Y.gpa <- gpagen(plethodon$land) #GPA-alignment 
aligned_landmarks<-two.d.array(Y.gpa$coords) #convert to 2D array for analysis
#fit regression model to predict relationship 
grp <- as.factor(plethodon$species)
names(grp) = rownames(aligned_landmarks)
data <- list(Y=aligned_landmarks, grp=grp)
mod <- mvols(Y~grp, data=data)

# dfa
da1 <- mvgls.dfa(mod)

#look at how different the two groups are on DFA axis 1
plot(da1)
#in this case there is only one axis, i think because there are only two groups
#look at da1$scores. if there were multiple columns we could do a biplot like in PCA
da1$scores

#now plot mean shape for each group 

ref <- mshape(Y.gpa$coords)
X <- model.matrix(~grp)[, -1, drop = FALSE]

preds <- shape.predictor(Y.gpa$coords, x = X,
Intercept = TRUE,
pred1 = 0,
pred2 = 1)

plotRefToTarget(ref, preds$pred1, mag = 1); title(levels(grp)[1])
plotRefToTarget(ref, preds$pred2, mag = 1); title(levels(grp)[2])