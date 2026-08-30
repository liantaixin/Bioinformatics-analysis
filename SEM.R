
#install.packages("plspm")
rm(list=ls())
library(plspm)
library(ggplot2)
library(gridExtra)
setwd("")

data <- read.csv("data2.csv", header = TRUE)



comdata <- list(CPDOE = "CPDOE", 
                As = "As",  
                Lat = c("Longitude", "Latitude"),
                Ni = "Ni", 
                HM = c("Cd", "Cu", "Pb", "Zn", "Hg"),
                TOC = "TOC",
                Temperature = "Temperature"
                )

comdata

# 定义潜变量列
latent_vars <- c("CPDOE", "As", "Lat", 
                 "Ni", "HM",  
                 "TOC", "Temperature")




# Path Relationship
#model_formulas <- list(
#  CPDOE = ~ As + Lat + Ni + Cd + Cu + Pb + Zn + Hg + TOC + Temperature,
#  As   = ~ Lat + Temperature,
#  Ni   = ~ Lat + Temperature,
#  Cd   = ~ Lat + Temperature,
#  Cu   = ~ Lat + Temperature,
#  Pb   = ~ Lat + Temperature,
#  Zn   = ~ Lat + Temperature,
#  Hg   = ~ Lat + Temperature,
#  TOC = ~  Lat + Temperature,
#  Temperature = ~ 1,
#  Lat  = ~ 1
#  )


model_formulas <- list(
  CPDOE = ~ As + Lat + Ni + HM + TOC + Temperature,
  As   = ~ Lat + Temperature,
  Ni   = ~ Lat + Temperature,
  HM   = ~ Lat + Temperature,
  TOC = ~  Lat + Temperature,
  Temperature = ~ 1,
  Lat  = ~ 1
)

dat_path <- matrix(1, nrow = length(latent_vars), ncol = length(latent_vars), 
                   dimnames = list(latent_vars, latent_vars))

dat_path

for (end_var in names(model_formulas)) {   
  rhs_vars <- all.vars(model_formulas[[end_var]]) 
  dat_path[end_var, rhs_vars] <- 1
  }
dat_path <- dat_path * lower.tri(dat_path)
print(dat_path)

dat_modes <- c("A", 7)

#PLS-PM
dat_pls <- plspm(data, dat_path, comdata, modes = dat_modes)
summary(dat_pls)



innerplot(dat_pls, colpos = 'red', colneg = 'blue', show.values = TRUE, lcol = 'gray', box.lwd = 0)



# Extract path coefficients

inner_model <- dat_pls$inner_model

path_coefficients <- bind_rows(lapply(names(inner_model), 
                                      function(name) {data.frame(Predictor = rownames(inner_model[[name]]), 
                                                                 Response = name, Estimate = inner_model[[name]][, "Estimate"], 
                                                                 StdError = inner_model[[name]][, "Std. Error"], 
                                                                 tValue = inner_model[[name]][, "t value"], 
                                                                 pValue = inner_model[[name]][, "Pr(>|t|)"]
                                                                 )
                                        })) %>%  
  filter(Predictor != "Intercept")


r_squared <- as.data.frame(dat_pls$inner_summary) %>%  
  select(Type, R2) %>%  
  filter(Type == "Endogenous") %>%  
  mutate(Response = rownames(.)) %>%  
  select(Response, R2)


path_coefficients <- path_coefficients %>%  
  left_join(r_squared, by = "Response") %>%  
  arrange(Response, Predictor) %>%  
  mutate(Significance = ifelse(pValue < 0.001, "***",
                               ifelse(pValue < 0.01, "**",
                                      ifelse(pValue < 0.05, "*", "ns"))))

print(path_coefficients)

# Evaluate the superiority of the model
dat_pls$gof

# View the direct or indirect influence status between variables
dat_pls$effects

effects <- data.matrix(dat_pls$effects) 
effects
write.csv(effects, file = "effects.csv", row.names = TRUE)

write.csv(path_coefficients, file = "path_coefficients2.csv", row.names = TRUE)

dat_pls

