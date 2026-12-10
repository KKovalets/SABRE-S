The SABRE-S is a stationary Eulerian-Lagrangian model of Sinking Aggregates with Ballasting and Remineralisation Effects. It is used to solve steady-state equations describing gravitational sinking of particulate aggregates with organic (POC) and mineral (opals and CaCO3) components. The aggregate components remineralise under different factors. In our model POC component is influenced by age of particle, temperature and oxygen concentration. 
Opal component degradation is influenced by temperature only (the user can optionally include oxygen and age-dependence, if he finds it necessary). 
CaCO3 degradation rate is dependent on calcite saturation only or 0. 
The aggregate can be considered consisting 1, 2 or 3 different components. The user can also include other components, with same parameters.

SABRE-S.f90 is the source file. It was tested under Windows 11 using Intel Fortran Compiler with VS2008 shell.

Input files: 
Input1.nml, - number of components, output path and filenames are defined here
Input2.nml - model parameters are defined here. 
The model parameters should be specified in the order. 
We recommend 1 -POC component, 2 - opals, 3 - CaCO3.
We use this order for all parameters, but other order can be defined by user. 

*temperature profile file, ex. "Atlantic Temperature.dat"* - temperature profile (C), 
*oxygen concentration file, ex. "Atlantic Oxygen.dat"* - oxygen concentration profile (kg/m^3).
Optionally, user can include file for CO3 concentration and CO3 saturation concentration, if calcite degradation is included.

Output files: 
If a time-independent degradation rate is considered,
Fd(z)_0.dat - total POM flux profile (kg/m^2/s), 
Sp(z)_0.dat - total POM concentration profile (kg/m^3),  
Fd(z)_norm_0.dat, Sp(z)_norm_0.dat - normalized total POM flux and concentration profiles. 
If time-dependent degradation rate is considered:
Fd(z)_1.dat - total POM flux profile (kg/m^2/s), 
Sp(z)_1.dat - total POM concentration profile (kg/m^3),  
Fd(z)_norm_1.dat, Sp(z)_norm_1.dat - normalized total POM flux and concentration profiles.

For concentrations and fluxes of separate components following filenames are used 
Fd1(z)_0.dat, Fd2(z)_0.dat, Fd3(z)_0.dat, 
Fd1(z)_1.dat, Fd2(z)_1.dat, Fd3(z)_1.dat,
Fd1(z)_norm_0.dat, Fd2(z)_norm_0.dat, Fd3(z)_norm_0.dat,
Fd1(z)_norm_1.dat, Fd2(z)_norm_1.dat, Fd3(z)_norm_1.dat, etc..
Here 1 is a POC component, 2 - opals, 3 - CaCO3. 
We use this order for all parameters, but other order can be defined by user. 
For example Sp1(z)_norm_0.dat is normalized POC concentration for age-independent degradation rate;
Sp1(z)_norm_1.dat is normalized POC concentration for age-dependent degradation rate;


How to use:
Step 1: input the parameters into input-files. First, input number of fraction and filenames for temperature, oxygen concentration in Input1.nml file. 
Set also filenames for CO3 concentration and CO3 saturated concentration if calcite degradation is considered.
Follow the instructions to input the data correctly. In this release parameters and temperature and oxygen profiles are set as ones that were used in our simulations for the Atlantic Ocean.


Step 2: input the model parameters into Input2.nml. Follow the instructions to input the data correctly. 
The aggregate can be considered consisting 1, 2 or 3 different components. 
The user can also include other components, with same parameters.
The model parameters should be specified in the order. 
We recommend 1 -POC component, 2 - opals, 3 - CaCO3.
We use this order for all parameters, but other order can be defined by user. 

Note that program has different working modes.
a) mode parameter is a velocity calculation mode. 
If mode=0 then velocity is calculated with general nonlinear Stokes formula with iterative calculation algorithm;
If mode=1 then the simplifies power-law formula for Re<<1 is used, with parameters Cw and η calculated in the program;
If mode=2 then the simplifies power-law formula for Re<<1 is used, Cw and η predefined by user

b) modecaco3 parameter is a calcite degradation parameter;
If modecaco3=1 then calcite degradation dependent on calcite saturation is included
If modecaco3=0 then calcite degradation is not included.

c) datamode parameter specifies the way the boundary conditions are defined;
If datamode=0 then the boundary conditions are defined by total POM concentration (Sp_measur);
If datamode=1 then the boundary conditions are defined by total POM flux (Fd_measur); 
If datamode=2 then the boundary conditions are defined by separate component concentrations (conc array); 
If datamode=3 then the boundary conditions are defined by separate component fluxes (flux array); 
For datamode = 2 and 3 the component mass fractions pM are also defined by separate component concentrations or fluxes. 

Step 3: If you want to model some specific ocean and change temperature and oxygen concentration profiles, replace the corresponding temperature and oxygen data-files and corresponding measurements data (Z_measur and Sp_measur, or Fd_measur, or flux, or conc..) in the input-files. You can found measurements data in https://github.com/KKovalets/EuLag_DataSet repository or in EuLag_DataSet release https://github.com/KKovalets/EuLag_DataSet/releases/tag/v0.0.0 . 
Change the corresponding parameters n_data1 and n_data2 in the input-file. n_data1 is a number of lines in temperature and n_data2 is a number of lines in oxygen concentration file. n_data3 is a number of  lines in calcite degradation parameters files, such as CO3 concentration and CO3 saturation concentration, if calcite degradation is included.

Step 4: Compile an executable file using SABRE-S.f90 and run it.
