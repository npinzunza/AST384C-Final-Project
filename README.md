# AST384C-Final-Project

## Methods
We fit the parameters of an ellipsoidal dark matter halo using MCMC.  It is common to use MCMC for fitting the potentials and densities of galactic DM halos (e.g. Ou et al. (2024)), as we cannot actually observe them directly.  The difference here is the application of ellipsoidal symmetry, which allows for direct theoretical prediction of the circular velocity curve in the galactic plane given an ellipsoidal density profile.  We measure predictions for a given model against data used by Ou et al. (2024).  Our priors are quite basic; they are taken from Dehnen and Binney (1998).  Frankly, they could use improvement.

## Repository Guide
```project.py``` is the main program.  This file will calibrate and run the MCMC.  Here, one will find ```log_likelihood```, ```log_prior```, and the ```EnsembleSampler```.

```DB1998.py``` is a supplementary program which stores the constants used throughout the program as well as the density functions ```rho_sphere```, ```rho_disk``` and the circular velocity function ```v2c```.  The density functions are taken from Dehnen and Binney (1998) and the circular velocity formula is from Galactic Dynamics, 2nd Ed. by Binney and Tremaine, equation (2.132).

The directory ```data``` has a file ```readme.txt``` which gives the link to download the data necessary to run the program.  It could not fit here in this repository as it is a large ```.fits``` file (>100MB).

The directory ```resources``` contains the aforementioned papers Dehnen and Binney (1998) and Ou et al. (2024).

The directory ```supplements``` has the project presentation and some results of the MCMC.

## Results
At first, we tried optimizing 6 parameters as in Dehnen and Binney (1998).  These were the total characteristic disk surface density, the characteristic halo and bulge densities, and the halo double power law and its scale length.  This resulted in a chain which had a larger bulge density than what we would have liked (```./supplements/walkers.png```).  This could be fixed by priors, for example by constraining the rotation curve with Oort's constants as they do in Dehnen and Binney (1998), and perhaps using other constraints on the inner rotation curve where the bulge is prevalent.  In general, the degeneracy of the problem allows for such things to happen since the rotation curve is dependent on the total mass of the galaxy, not just the masses of any individual components.  Thus, we found it appropriate to restrict ourselves to optimizing a single component, namely the halo, and taking the rest of the parameters for the various components on good faith.

Optimizing only the parameters of the halo resulted in banana shaped corner plots (```./supplements/corner.png```).  These types of chains result from a degenerate parameter space.  In any case, the walkers did not quite converge, though they look close.  In general, this project is severely limited by the large amount of time that the MCMC takes to calculate the circular velocities.  The data was trimmed from O(10^5) points to O(100), and each likelihood calculation is still O(1-10ms) for a single point, meaning that a standard run of 1000 steps with ~30 walkers can easily take many hours.

The most interesting parameters that we studied (in my opinion) are the power law parameters ```yh``` and ```Bh``` which denote the inner and outer power laws, respectively, so that the density has slope ```-yh``` within the scale radius and ```-Bh``` beyond it.  The walkers definitely need more time to converge, but they walked from fiducial values taken from Dehnen and Binney (1998) to the values which appear in the NFW profile, one of the most common dark matter profiles used in modern study.
