## OpenFOAMLearningRecord
* I just want to record something setting about OpenFOAM, which may be help me quickly to set my case.
* the first is the two method to set the probes about how to monitor pressure.

the most important thing in OpenFOAM case ,especially in liuqid sloshing, in OpenFOAM
```
p_rgh  = p - rho * gh
```
but the gh  = g * hRef, the default value of hRef is zero in the free surface, and when you
probes under the free surface, the gh is negetive, so p_rgh = p - rho * gh > p, which may be 
may you cause some issues.
so when we monitor the pressure, we should set the field as p.




