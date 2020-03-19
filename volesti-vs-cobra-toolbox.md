In this thread we use`volesti` to sample feasible flux solutions in a metabolic network and we compare its efficiency with Matlab toolbox [cobra](https://github.com/opencobra/cobratoolbox). Given the stoichiometric matrix of a metabolic network the set of feasible flux distributions (steady states) is defined by a convex polytope. Sampling uniformly distributed steady states is a [powerful tool](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6718391/) to study metabolism under changing conditions. In particular, one could estimate the probability density mass of the marginal distribution of a specific reductase flux.  
 
We uniformly sample steady states from the metabolic network of Escherichia coli given [here](http://bigg.ucsd.edu/models) to illustrate the marginal distribution of ATP synthase reductase flux.  

The following Matlab script samples uniformly distributed points from the convex polytope induced by the metabolic network of Escherichia coli and creates the histogram of the values of coordinates that correspond to ATP synthase reductase flux (12th coordinate). It uses the CHRR algorithm. 
```
load('e_coli_core.mat')
model = e_coli_core;
ATP = 'ATPS4r'; 
ibm = find(ismember(model.rxns, ATP)); % column index of the ATP demand reaction
model.c = zeros(length(model.c),1);
model.csense=model.csense';
[~, roundedPolytope, ~, ~] = chrrSampler(model, 1, 1,0);
nbins = 20;
sampling_times = [];
counter = 1;

for numSteps = [1 5:5:40]
  tic
  samples = genSamples( roundedPolytope,numSteps, 2000);
  sampling_times = [sampling_times toc];
  [yUn, xUn] = hist(samples(ibm, :), nbins);
  subplot(3, 3, counter);
  plot(xUn, yUn);
  xlabel('Flux (mmol/gDW/h)')
  ylabel('# samples')
  title(strcat('number of Steps = ', num2str(numSteps)));
  counter = counter + 1;
end
```  
We get the following plots  
![cdhr_figs](https://user-images.githubusercontent.com/29889291/77107400-4e6a1580-6a29-11ea-88df-9addc60dfac9.png)

