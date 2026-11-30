# Simulating a Plant Breeding Program

This article will briefly outline a strategy for writing plant breeding
program simulations in AlphaSimR using a very simple clonal breeding
program as an example. This example will model the breeding program for
20 years. The example will also generate plots to show the change in
mean genetic value and genetic variance over time for the first stage of
the breeding program.

Complete code for the simulation is provided after step 6. The steps
in-between demonstrate the process used to write this code. Note that
some intermediate steps provide invalid code, so you shouldn’t run code
for the intermediate steps. Only run the final, complete code.

Step 7 then extends the simulation into the form most simulation studies
take: a burn-in period, alternative scenarios run in the years after it,
and replicates, with the results collected for comparison.

## 1. Translate program description to code

Begin by translating a description of the breeding program directly into
AlphaSimR code. Don’t worry about whether or not the code runs just yet
and instead focus on making sure that the code is faithful
representation of the breeding program’s description. This code will be
used later when you write code that will actually run.

### Breeding program description by year

#### Year 1 (Crossing)

Make 100 bi-parental crosses at random using all clones from Stage 2 and
Stage 3 yield trials as parents. The total number of parents will be 60.

#### Year 2 (Seedlings)

Grow out 10 seeds per bi-parental family for a total of 1000 F1
seedlings.

#### Year 3 (Stage 1)

Clonally propagate all seedlings for Stage 1 testing. Stage 1 testing is
performed using a single plot per clone and has a residual error
variance of 4.

#### Year 4 (Stage 2)

Select the best 50 clones from Stage 1 yield trial to advance to Stage
2. Stage 2 is performed using four replicate plots and has a residual
error variance of 4.

#### Year 5 (Stage 3)

Select the best 10 clones from Stage 2 to advance to Stage 3. Stage 3 is
performed using eight replicate plots and has a residual error variance
of 4.

### Description as code

``` r

# Year 1 (Crossing)
Parents = c(Stage2, Stage3)
F1 = randCross(Parents, nCrosses=100, nProgeny=10)

# Year 2 (Seedlings)
Seedlings = F1

# Year 3 (Stage 1)
Stage1 = setPheno(Seedlings, reps=1, varE=4)

# Year 4 (Stage 2)
Stage2 = selectInd(Stage1, nInd=50)
Stage2 = setPheno(Stage2, reps=4, varE=4)

# Year 5 (Stage 3)
Stage3 = selectInd(Stage2, nInd=10)
Stage3 = setPheno(Stage3, reps=8, varE=4)
```

## 2. Create founder haplotypes

This will be your first piece of executable code. I suggest using the
founder haplotypes to represent your initial parents, so you will need
60 individuals.

``` r

founderPop = runMacs(nInd=60, nChr=4, segSites=1000)
```

## 3. Set simulation parameters

We will only add a single trait to this simulation. The mean and
variance of this trait will represent the mean and variance of the
initial parents. Since there is no selection between crossing the
parents and growing Stage 1 clones, these values will also approximately
equal the mean and variance of the initial Stage 1 clones.

``` r

SP = SimParam$
  new(founderPop)$
  addTraitA(1000)
```

## 4. Fill breeding program pipeline

The purpose of this stage is to place unique individuals in every stage
of the breeding program. We don’t want the exact same individuals to be
in multiple stages of the breeding program at the same time. We will
generate all individuals from the initial parents, so they won’t have
the generational differences we’d expect in a real breeding program.
This generational difference will be created later in the simulation as
future years are simulated.

``` r

Parents = newPop(founderPop)

# Year 5 (Stage 3)
F1 = randCross(Parents, nCrosses=100, nProgeny=10)
Seedlings = F1
Stage1 = setPheno(Seedlings, reps=1, varE=4)
Stage2 = selectInd(Stage1, nInd=50)
Stage2 = setPheno(Stage2, reps=4, varE=4)
Stage3 = selectInd(Stage2, nInd=10)
Stage3 = setPheno(Stage3, reps=8, varE=4)

# Year 4 (Stage 2)
F1 = randCross(Parents, nCrosses=100, nProgeny=10)
Seedlings = F1
Stage1 = setPheno(Seedlings, reps=1, varE=4)
Stage2 = selectInd(Stage1, nInd=50)
Stage2 = setPheno(Stage2, reps=4, varE=4)

# Year 3 (Stage 1)
F1 = randCross(Parents, nCrosses=100, nProgeny=10)
Seedlings = F1
Stage1 = setPheno(Seedlings, reps=1, varE=4)

# Year 2 (Seedlings)
F1 = randCross(Parents, nCrosses=100, nProgeny=10)
Seedlings = F1

# Year 1 (Crossing)
F1 = randCross(Parents, nCrosses=100, nProgeny=10)
```

## 5. Simulate 20 years of breeding

This part of the script will model the breeding program in action. Thus,
you need to advance material as it would be advanced in a real breeding
program. This means you need to be careful not to delete or overwrite a
population you need later. The most efficient way of doing this is
usually to start at the final stage of the breeding program and work
your way toward earlier stages, because this often lets you avoid making
copies of populations.

``` r

for(year in 1:20){
  # Year 5 (Stage 3)
  Stage3 = selectInd(Stage2, nInd=10)
  Stage3 = setPheno(Stage3, reps=8, varE=4)
  
  # Year 4 (Stage 2)
  Stage2 = selectInd(Stage1, nInd=50)
  Stage2 = setPheno(Stage2, reps=4, varE=4)
  
  # Year 3 (Stage 1)
  Stage1 = setPheno(Seedlings, varE=4)
  
  # Year 2 (Seedlings)
  Seedlings = F1
  
  # Year 1 (Crossing)
  Parents = c(Stage3, Stage2)
  F1 = randCross(Parents, nCrosses=100, nProgeny=10)
}
```

## 6. Report results

I like to write code for reporting results at the end, but the code
itself often needs to occur within code you’ve already written. This is
the case in this simulation, because we are overwriting populations in
each new year. Thus, we must save summary data in each year.

First, we need to create a couple of vectors for storing the summary
data. This code needs to occur before simulating the 20 years of
breeding.

``` r

meanStage1 = numeric(20)
varStage1 = numeric(20)
```

Then, the code for reporting the results needs to occur inside the loop
for simulating 20 years of breeding.

``` r

for(year in 1:20){
  # Code for advancing one year
  
  # Report mean and variance
  meanStage1[year] = meanG(Stage1)
  varStage1[year] = varG(Stage1)
}
```

Finally, here is the code for generating plots of the summary data. This
code occurs after the simulation is complete.

``` r

plot(1:20, meanStage1, type="l", xlab="Year", ylab="Mean", main="Mean Stage 1")
plot(1:20, varStage1, type="l", xlab="Year", ylab="Variance", main="Variance Stage 1")
```

## Full Code

``` r

library(AlphaSimR)

## Create founder haplotypes
founderPop = runMacs(nInd=60, nChr=4, segSites=1000)

## Set simulation parameters
SP = SimParam$
  new(founderPop)$
  addTraitA(1000)

## Fill breeding program pipeline
Parents = newPop(founderPop)

# Year 5 (Stage 3)
F1 = randCross(Parents, nCrosses=100, nProgeny=10)
Seedlings = F1
Stage1 = setPheno(Seedlings, reps=1, varE=4)
Stage2 = selectInd(Stage1, nInd=50)
Stage2 = setPheno(Stage2, reps=4, varE=4)
Stage3 = selectInd(Stage2, nInd=10)
Stage3 = setPheno(Stage3, reps=8, varE=4)

# Year 4 (Stage 2)
F1 = randCross(Parents, nCrosses=100, nProgeny=10)
Seedlings = F1
Stage1 = setPheno(Seedlings, reps=1, varE=4)
Stage2 = selectInd(Stage1, nInd=50)
Stage2 = setPheno(Stage2, reps=4, varE=4)

# Year 3 (Stage 1)
F1 = randCross(Parents, nCrosses=100, nProgeny=10)
Seedlings = F1
Stage1 = setPheno(Seedlings, reps=1, varE=4)

# Year 2 (Seedlings)
F1 = randCross(Parents, nCrosses=100, nProgeny=10)
Seedlings = F1

# Year 1 (Crossing)
F1 = randCross(Parents, nCrosses=100, nProgeny=10)

## Create vectors for output
meanStage1 = numeric(20)
varStage1 = numeric(20)

## Simulate 20 years of breeding
for(year in 1:20){
  # Year 5 (Stage 3)
  Stage3 = selectInd(Stage2, nInd=10)
  Stage3 = setPheno(Stage3, reps=8, varE=4)
  
  # Year 4 (Stage 2)
  Stage2 = selectInd(Stage1, nInd=50)
  Stage2 = setPheno(Stage2, reps=4, varE=4)
  
  # Year 3 (Stage 1)
  Stage1 = setPheno(Seedlings, reps=1, varE=4)
  
  # Year 2 (Seedlings)
  Seedlings = F1
  
  # Year 1 (Crossing)
  Parents = c(Stage3, Stage2)
  F1 = randCross(Parents, nCrosses=100, nProgeny=10)
  
  # Report mean and variance
  meanStage1[year] = meanG(Stage1)
  varStage1[year] = varG(Stage1)
}

## Plot mean and variance
plot(1:20, meanStage1, type="l", xlab="Year", ylab="Mean", main="Mean Stage 1")
```

![](SimulatePlantBreedingProgram_files/figure-html/unnamed-chunk-9-1.png)

``` r

plot(1:20, varStage1, type="l", xlab="Year", ylab="Variance", main="Variance Stage 1")
```

![](SimulatePlantBreedingProgram_files/figure-html/unnamed-chunk-9-2.png)

## 7. Compare scenarios with a burn-in and replicates

A single run of a breeding program tells you little on its own. The
usual purpose of a simulation is to compare alternative versions of a
program, and that comparison needs three things the code above does not
have.

- A **burn-in**: a period of breeding under the current program before
  the alternatives begin. The founders produced by `runMacs` have never
  been selected, so the first years of any program are atypical. The
  burn-in puts the program into a realistic state before the scenarios
  start to differ.
- **Scenarios**: the alternative programs being compared, each run
  forward for a number of future years after the burn-in.
- **Replicates**: independent repeats of the whole process, each with
  new founders and a new burn-in. A simulation is a random draw, so a
  difference between scenarios means nothing until you know how much it
  varies between replicates.

As an example, we will compare the program above with an alternative
that uses the same number of plots each year. The current program tests
1000 Stage 1 clones in one plot each, 50 Stage 2 clones in four plots
each and 10 Stage 3 clones in eight plots each, for 1280 plots. The
alternative makes 80 crosses instead of 100, giving 800 Stage 1 clones,
and spends the 200 plots this saves on testing Stage 2 clones in eight
plots each instead of four. It trades selection intensity in Stage 1 for
accuracy in Stage 2. Keeping the number of plots equal is what makes
this a fair comparison: an alternative that simply tested more material
would win by spending more.

### Burn-in and future years within replicates

The code below follows the layout used in the example simulations that
accompany Bančič et al. (2025), [Plant breeding simulations with
AlphaSimR](https://doi.org/10.1002/csc2.21312). Each replicate creates
new founders, fills the pipeline as in step 4, and then runs two loops
over years: a burn-in of 10 years under the current program, followed by
10 future years under the scenario’s program. The two loops advance the
stages exactly as the loop in step 5 does, and the only difference
between them is the number of crosses and the number of Stage 2 plots.
Results for each year are stored in a data frame called `output`, with
one row per year, and the data frame for each replicate is added to a
list called `results`.

``` r

library(AlphaSimR)
set.seed(1234)

## Global parameters
nReps = 5
nBurnin = 10
nFuture = 10
nCycles = nBurnin + nFuture

results = list()
for(scenarioName in c("Current", "Alternative")){
  ## Settings used in the future years
  if(scenarioName == "Current"){
    nCrosses = 100
    nRepStage2 = 4
  }else{
    nCrosses = 80
    nRepStage2 = 8
  }

  for(REP in 1:nReps){
    ## Data frame for this replicate's results
    output = data.frame(year = 1:nCycles,
                        rep = REP,
                        scenario = scenarioName,
                        meanG = numeric(nCycles),
                        varG = numeric(nCycles))

    ## Create founder haplotypes
    founderPop = runMacs(nInd=60, nChr=4, segSites=1000)

    ## Set simulation parameters
    SP = SimParam$
      new(founderPop)$
      addTraitA(1000)

    ## Fill breeding program pipeline
    Parents = newPop(founderPop)

    # Year 5 (Stage 3)
    F1 = randCross(Parents, nCrosses=100, nProgeny=10)
    Seedlings = F1
    Stage1 = setPheno(Seedlings, reps=1, varE=4)
    Stage2 = selectInd(Stage1, nInd=50)
    Stage2 = setPheno(Stage2, reps=4, varE=4)
    Stage3 = selectInd(Stage2, nInd=10)
    Stage3 = setPheno(Stage3, reps=8, varE=4)

    # Year 4 (Stage 2)
    F1 = randCross(Parents, nCrosses=100, nProgeny=10)
    Seedlings = F1
    Stage1 = setPheno(Seedlings, reps=1, varE=4)
    Stage2 = selectInd(Stage1, nInd=50)
    Stage2 = setPheno(Stage2, reps=4, varE=4)

    # Year 3 (Stage 1)
    F1 = randCross(Parents, nCrosses=100, nProgeny=10)
    Seedlings = F1
    Stage1 = setPheno(Seedlings, reps=1, varE=4)

    # Year 2 (Seedlings)
    F1 = randCross(Parents, nCrosses=100, nProgeny=10)
    Seedlings = F1

    # Year 1 (Crossing)
    F1 = randCross(Parents, nCrosses=100, nProgeny=10)

    ## Burn-in years under the current program
    for(year in 1:nBurnin){
      # Year 5 (Stage 3)
      Stage3 = selectInd(Stage2, nInd=10)
      Stage3 = setPheno(Stage3, reps=8, varE=4)

      # Year 4 (Stage 2)
      Stage2 = selectInd(Stage1, nInd=50)
      Stage2 = setPheno(Stage2, reps=4, varE=4)

      # Year 3 (Stage 1)
      Stage1 = setPheno(Seedlings, reps=1, varE=4)

      # Year 2 (Seedlings)
      Seedlings = F1

      # Year 1 (Crossing)
      Parents = c(Stage3, Stage2)
      F1 = randCross(Parents, nCrosses=100, nProgeny=10)

      # Report mean and variance
      output$meanG[year] = meanG(Stage1)
      output$varG[year] = varG(Stage1)
    }

    ## Future years under the scenario's program
    for(year in (nBurnin+1):nCycles){
      # Year 5 (Stage 3)
      Stage3 = selectInd(Stage2, nInd=10)
      Stage3 = setPheno(Stage3, reps=8, varE=4)

      # Year 4 (Stage 2)
      Stage2 = selectInd(Stage1, nInd=50)
      Stage2 = setPheno(Stage2, reps=nRepStage2, varE=4)

      # Year 3 (Stage 1)
      Stage1 = setPheno(Seedlings, reps=1, varE=4)

      # Year 2 (Seedlings)
      Seedlings = F1

      # Year 1 (Crossing)
      Parents = c(Stage3, Stage2)
      F1 = randCross(Parents, nCrosses=nCrosses, nProgeny=10)

      # Report mean and variance
      output$meanG[year] = meanG(Stage1)
      output$varG[year] = varG(Stage1)
    }

    ## Save this replicate's results
    results = append(results, list(output))
  }
}
results = do.call(rbind, results)
head(results)
#>   year rep scenario       meanG      varG
#> 1    1   1  Current -0.09274229 1.0624931
#> 2    2   1  Current -0.02655426 0.8474687
#> 3    3   1  Current  0.91732504 0.6363464
#> 4    4   1  Current  0.99483335 0.8068788
#> 5    5   1  Current  0.90321451 0.8085924
#> 6    6   1  Current  1.68286422 0.7582465
```

In a real study, this code is usually split into scripts that are run
with `source`, as described under Miscellaneous comments below. The
companion code for the paper keeps the global parameters, the creation
of founders, the filling of the pipeline and the advancing of one year
in separate scripts, and each scenario has its own main script that
sources them. Both year loops then call the same script for advancing a
year, and each scenario saves its `results` to a file with `saveRDS`, so
that the scenarios can be run as separate jobs and combined afterward.

### Summarize the results

Average the replicates within each scenario and year, and plot the mean
and variance of genetic values in Stage 1 over the whole simulation. The
dotted line marks the end of the burn-in. The two scenarios run the same
program until then, so any difference before it is only random variation
between replicates.

``` r

avg = aggregate(cbind(meanG, varG) ~ scenario + year, data=results,
                FUN=mean)

plot(meanG ~ year, data=avg[avg$scenario == "Current", ],
     type="l", ylim=range(avg$meanG), xlab="Year", ylab="Mean",
     main="Mean Stage 1")
lines(meanG ~ year, data=avg[avg$scenario == "Alternative", ], lty=2)
abline(v=nBurnin, lty=3)
legend("topleft", legend=c("Current", "Alternative"), lty=1:2)
```

![](SimulatePlantBreedingProgram_files/figure-html/unnamed-chunk-11-1.png)

``` r


plot(varG ~ year, data=avg[avg$scenario == "Current", ],
     type="l", ylim=range(avg$varG), xlab="Year", ylab="Variance",
     main="Variance Stage 1")
lines(varG ~ year, data=avg[avg$scenario == "Alternative", ], lty=2)
abline(v=nBurnin, lty=3)
legend("topright", legend=c("Current", "Alternative"), lty=1:2)
```

![](SimulatePlantBreedingProgram_files/figure-html/unnamed-chunk-11-2.png)

To compare the scenarios, measure each replicate’s gain over the future
years, from the end of the burn-in to the final year. This removes the
part of the variation between replicates that comes from the burn-in.
The mean and its standard error for each scenario then show whether the
difference between them is larger than the variation between replicates.

``` r

burnin = results[results$year == nBurnin, ]
final = results[results$year == nCycles, ]
final$gain = final$meanG - burnin$meanG
aggregate(gain ~ scenario, data=final,
          FUN=function(x) c(mean=mean(x), se=sd(x)/sqrt(length(x))))
#>      scenario gain.mean   gain.se
#> 1 Alternative 3.0219351 0.3570040
#> 2     Current 2.4177459 0.2344825
```

Five replicates keep this article quick to build, but they are too few
for a reliable conclusion. A real study would use enough replicates for
the standard errors to be small next to the difference between the
scenarios, and would look at the genetic variance as well as the gain,
because a scenario that gains faster by using up genetic variance may
fall behind over a longer horizon.

Here, each scenario runs its own burn-in from its own founders, so the
two scenarios are compared as independent samples. A more precise
comparison is possible by saving the state of the simulation at the end
of each replicate’s burn-in, including `SP`, with `saveRDS`, and
starting every scenario from that saved state. The scenarios in a
replicate then share their founders and burn-in, and the difference
between them can be taken within each replicate.

## Miscellaneous comments

You can write chunks of code as R scripts and call one script from
another using the `source` function. I typically do this to modularize
my code. I rarely write a simulation as single script, as shown in this
example.

You may also consider defining your own functions to produce tidier
code. See this help document for an example of how to write a function:

``` r

?`function`
```

A convenient way to avoid overwriting populations is saving them to a
list. This requires more memory and makes coding a bit more complicated,
so I rarely use this approach. However, it does let you save all data
from your simulation which can come in handy when you forget to measure
something that you realize you need later. Below is a brief
demonstration:

``` r

library(AlphaSimR)

founderPop = quickHaplo(nInd=50, nChr=4, segSites=1000, inbred=TRUE)

SP = SimParam$
  new(founderPop)$
  addTraitA(1000)

Parents = newPop(founderPop)

# Create list for generations F1 through F10
Pop = vector("list", 10) 

# Produce F1s from a random biparental cross
Pop[[1]] = randCross(Parents, nCrosses=1, nProgeny=1000) 

# Produce F2 through F10 generations using selfing
for(i in 2:10){
  Pop[[i]] = self(Pop[[i-1]]) 
}

# Calculate genetic variance by generation
lapply(Pop, varG) 
#> [[1]]
#>              Trait1
#> Trait1 1.201973e-30
#> 
#> [[2]]
#>           Trait1
#> Trait1 0.2291505
#> 
#> [[3]]
#>         Trait1
#> Trait1 0.34273
#> 
#> [[4]]
#>           Trait1
#> Trait1 0.3898571
#> 
#> [[5]]
#>           Trait1
#> Trait1 0.4280466
#> 
#> [[6]]
#>           Trait1
#> Trait1 0.4556548
#> 
#> [[7]]
#>           Trait1
#> Trait1 0.4573949
#> 
#> [[8]]
#>           Trait1
#> Trait1 0.4627719
#> 
#> [[9]]
#>           Trait1
#> Trait1 0.4654528
#> 
#> [[10]]
#>           Trait1
#> Trait1 0.4634352
```
