% FIGS8_KSWEEP  Safe-state cascade fraction against attended count K on four topologies, alpha = 0.5.
%  At each K the neighbor weight kappa is calibrated so that the expected number of immediate followers of a spontaneous departure
%  equals the golden shiner baseline branching ratio 0.27 (calib_kappa.m, same computation as b0_exact.m). Five seeds of 400 trials.
%  Writes figS8_Ksweep.mat and figS8_Ksweep.out. ZPK 2026

Ks = [3 6 12 24]; kinds = {'clique','random','ring','torus'}; alpha = 0.5; S = 5; target = 0.27;
kap = arrayfun(@(K) calib_kappa(K, alpha, target), Ks);
Nclique = [252 252 260 250]; Nother = [252 252 252 256];
FK = nan(4, numel(Ks), S);
for i = 1:4
    for k = 1:numel(Ks)
        if i == 1, N = Nclique(k); elseif i == 4, N = 256; else, N = Nother(k); end
        for sd = 1:S
            o = graph_sim(kinds{i}, N, Ks(k), alpha, 0, 400, 10, 0.01, 7000+100*i+10*k+sd, kap(k));
            FK(i,k,sd) = o.frac_departed;
        end
        fprintf('%-7s K=%2d kappa %.2f | cascade fraction %.4f +/- %.4f (SD, %d seeds)\n', kinds{i}, Ks(k), kap(k), mean(FK(i,k,:)), std(FK(i,k,:)), S);
    end
end
save('figS8_Ksweep.mat','FK','Ks','kap','kinds','alpha','target');
