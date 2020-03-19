In this topic we compare `volesti` with `CRAN` package `hitandrun`. We sample uniformly distributed points from convex polytopes and compare run-times. `hitandrun` supports only Random Directions Hit and Run (RDHR) and thus we use the same random walk from `volesti`. The following `R` script generates a random polytope for each dimension and samples `10000` points (walk length = 10) with both packages.   

```{r}
library(volesti)
library(hitandrun)
library(ggplot2)

N=10000
times_volesti = c()
times_hnr = c()
for (d in seq(from=10,to=100,by=10)) {
  
  P = gen_rand_hpoly(d, 8*d)
  tim = system.time({ sample_points(P, n=N, random_walk = list("walk" = "RDHR", "walk_length"=10)) })
  times_volesti = c(times_volesti, as.numeric(tim)[3])
  
  constr <- list(constr = P$A, dir=rep('<=', 8*d), rhs=P$b)
  tim = system.time({ hitandrun(constr, n.samples=N, thin=10) })
  times_hnr = c(times_hnr, as.numeric(tim)[3])
}
```
The following Table reports the run-times. 
| dimension  | volesti time | hitandrun time |  
| --- | --- | --- | --- |  
| 10  |   |   |  
| 20  |  |   |  
| 30  |   |   |  
| 40  |   |   |  
| 50  |   |   |  
| 60  |   |   |  
| 70  |   |   |  
| 80  |   |   |  
| 90  |   |   |  
| 100  |   |   |  

The following figure illustrates the asymptotic difference in run-time between `volesti` and `hitandrun`.  

