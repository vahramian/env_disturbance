Parameters are as follows:

Nsubjects:
Number of different communities (="subjects") studied in the dataset.

Nspecies:
Number of species in the multi species communities.

Model Parameters:
int_interval
int_minimum 
k0
capacity_half_interval
r0
growth_half_interval



xisfull
ximfull
== full dataset of xis and xim values. "xis" is the x_i abundance data in the "S"ingle-species communities and "xim" is the x_i abundance data in the "M"ulti-species communities.

normal_xis
normal_xim
== xisfull and ximfull parameters normalized to each species' carrying capacity. Also, in ximfull communities with only surviving species is removed and set equal to zero.

prm_full
== full dataset of model parameters (="prm"). Its size is Nsubjects*(Nspecies*(Nspecies+2))
Each row corresponds to each of the "Nsubjects" communities. The first Nspecies entries are growth rates, the second Nspecies entries are carrying capacities. Then the Nspecies^2 remaining entries are the interaction strengths matrix entries entered one row at a time.

Tline:
Range of values for T in the experiments.
NT = Size of Tline.

Cline:
Range of values for C in the experiments.
NC = size of Cline.