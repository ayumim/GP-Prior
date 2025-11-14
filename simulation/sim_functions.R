# simulation functions 

# HIGDON (2002) FUNCTION
hig02 <- function(s)
{
  s <- qunif(s, 0, 10)
  term1 <- sin(2*pi*s/10)
  term2 <- 0.2 * sin(2*pi*s/2.5)
  
  y <- term1 + term2
  return(y)
}

# HIGDON (2012) AND GRAMACY & LEE (2008) FUNCTION
hig02grlee08 <- function(x)
{
  x <- qunif(x, 0, 20)
  
  y <- ifelse(x<10, sin(pi*x/5) + 0.2*cos(4*pi*x/5), x/10 - 1)
  
  return(y)
}

grlee12 <- function(x)
{
  
  x <- qunif(x, 0.5, 2.5)
  term1 <- sin(10*pi*x) / (2*x)
  term2 <- (x-1)^4
  
  y <- term1 + term2
  return(y)
}


# cheng and sandu
chsan10 <- function(xx)
{
  
  x1 <- xx[,1]
  x2 <- xx[,2]
  
  fact1 <- cos(x1 + x2)
  fact2 <- exp(x1*x2)
  
  y <- fact1 * fact2
  return(y)
}

# ishigami
ishigami <- function(xx, a=7, b=0.1)
{
  
  x1 <- xx[,1]
  x2 <- xx[,2]
  x3 <- xx[,3]
  
  term1 <- sin(x1)
  term2 <- a * (sin(x2))^2
  term3 <- b * x3^4 * sin(x1)
  
  y <- term1 + term2 + term3
  return(y)
}

colville <- function(xx)
{
  x1 <- qunif(xx[,1], -10, 10)
  x2 <- qunif(xx[,2], -10, 10)
  x3 <- qunif(xx[,3], -10, 10)
  x4 <- qunif(xx[,4], -10, 10)
  
  term1 <- 100 * (x1^2-x2)^2
  term2 <- (x1-1)^2
  term3 <- (x3-1)^2
  term4 <- 90 * (x3^2-x4)^2
  term5 <- 10.1 * ((x2-1)^2 + (x4-1)^2)
  term6 <- 19.8*(x2-1)*(x4-1)
  
  y <- term1 + term2 + term3 + term4 + term5 + term6
  return(y)
}


curretal88exp <- function(xx)
{
  
  x1 <- xx[,1]
  x2 <- xx[,2]
  
  fact1 <- 1 - exp(-1/(2*x2))
  fact2 <- 2300*x1^3 + 1900*x1^2 + 2092*x1 + 60
  fact3 <- 100*x1^3 + 500*x1^2 + 4*x1 + 20
  
  y <- fact1 * fact2/fact3
  return(y)
}

# LIM ET AL. (2002) FUNCTION
limetal02pol <- function(xx)
{
  
  x1 <- xx[,1]
  x2 <- xx[,2]
  
  term1 <- (5/2)*x1 - (35/2)*x2
  term2 <- (5/2)*x1*x2 + 19*x2^2
  term3 <- -(15/2)*x1^3 - (5/2)*x1*x2^2
  term4 <- -(11/2)*x2^4 + (x1^3)*(x2^2)
  
  y <- 9 + term1 + term2 + term3 + term4
  return(y)
}


# HARTMANN 3-DIMENSIONAL FUNCTION
hart3 <- function(xx)
{
  
  alpha <- c(1.0, 1.2, 3.0, 3.2)
  
  A <- matrix(c(3.0, 10, 30,
                0.1, 10, 35,
                3.0, 10, 30,
                0.1, 10, 35), nrow=4, byrow=TRUE)
  
  P <- 10^(-4) * matrix(c(3689, 1170, 2673,
                          4699, 4387, 7470,
                          1091, 8732, 5547,
                          381, 5743, 8828), nrow=4, byrow=TRUE)
  n <- nrow(xx)
  y <- c()
  for(i in 1:n) {
    x_row <- matrix(rep(xx[i,], each=4), nrow=4, byrow=TRUE)
    inner <- rowSums(A*(x_row-P)^2)
    y[i] <- -sum(alpha * exp(-inner))
  }
  
  return(y)
}


# HARTMANN 6-DIMENSIONAL FUNCTION
hart6 <- function(xx)
{
  
  alpha <- c(1.0, 1.2, 3.0, 3.2)
  A <- matrix(c(10, 3, 17, 3.5, 1.7, 8,
         0.05, 10, 17, 0.1, 8, 14,
         3, 3.5, 1.7, 10, 17, 8,
         17, 8, 0.05, 10, 0.1, 14), nrow=4, byrow=TRUE)
  P <- 10^(-4) * matrix(c(1312, 1696, 5569, 124, 8283, 5886,
                   2329, 4135, 8307, 3736, 1004, 9991,
                   2348, 1451, 3522, 2883, 3047, 6650,
                   4047, 8828, 8732, 5743, 1091, 381), nrow=4, byrow=TRUE)
  
  n <- nrow(xx)
  y <- c()
  
  for(i in 1:n) {
    x_row <- matrix(rep(xx[i,], each=4), nrow=4, byrow=TRUE)
    inner <- rowSums(A*(x_row-P)^2)
    outer <- -sum(alpha * exp(-inner))
    y[i] <- -(2.58 + outer) / 1.94
  }
  return(y)
}
