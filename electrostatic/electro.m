function [out_u] = electro(a,t)

emagmodel = createpde("electromagnetic","electrostatic");
importGeometry(emagmodel,"Frame.STL");
%pdegplot(emagmodel,"EdgeLabels","on")

electromagneticBC(emagmodel,"Voltage",1000,"Edge",[1 2 4 6]);
electromagneticBC(emagmodel,"Voltage",0,"Edge",[3 5 7 8]); 
emagmodel.VacuumPermittivity = 8.8541878128E-12;

p = a*1e-6; %in Pa
electromagneticSource(emagmodel, 'ChargeDensity', p); % 1e-6 - 5e-6?
electromagneticProperties(emagmodel, "RelativePermittivity",1.00059); 

msh = generateMesh(emagmodel, 'Hmax', t);  % 0.01, 0.1, 0.125, 0.2, 0.5, 1

Rs = solve(emagmodel);
ef = Rs.ElectricField;   % struct with fields Ex, Ey (and Ez if 3D)
Ex = ef.Ex;
Ey = ef.Ey;
Emag = hypot(Ex, Ey);    % |E| in 2D

out_u = max(Emag);

end
