# this function calculates the retention probability based on individual length (L, in mm), mesh size (M, in mm) and coefficients presented in Morin et al. 2004. 
morin_ln_p  <- function(
    L,
    M = 0.25, # 250 micron mesh is the default
    # a, b, and C are constants from Morin et al. 2004
    a = -2.84,
    b = 5.8, 
    c = -3.18 
){
  RL = L / M
  a + b * log10(RL) + c * log10(RL)*log10(M)
}