clc;
clear;
warning('off');
folder_now = pwd;
datasets_name={'Banknote'};
% 'Banknote', 'COIL20', 'Cmc', 'Connect-4', 'Covtype', 'Isolet', 'Waveform',...
% 'Wifilocalization', 'chess_uni', 'phishing', 'satimage', 'uspst_uni'
for ds=1:length(datasets_name)
    dataset=datasets_name{ds};
    file = strcat(pwd, '\data\', dataset, '.mat');
    load(file);

    if exist('X', 'var') && exist('Y', 'var')

    elseif exist('fea', 'var') && exist('gt', 'var')
        X = fea;
        Y = gt;
    elseif exist('fea', 'var') && exist('gnd', 'var')
        X = fea;
        Y = gnd;
    elseif exist('X_person1', 'var') && exist('Y_person1', 'var')
        X = X_person1;
        Y = Y_person1;
    else
        error('The variable names in the dataset do not match expectations (should contain X and Y, or fea and gt, or fea and gnd)');
    end

    X=double(X);

    filename = strcat(dataset, ".xlsx");
    if exist(filename,'file')
        disp("跳过");
        continue;
    end
    class=length(unique(Y));
    [n,d]=size(X);
    numNearestAnchor = 5;

    result=[];
    ACCs=[];
    NMIs=[];
    Puritys=[];

    measureCount=30;

    for numAnchor =[32, 64, 128, 256, 512, 1024]
        mu = 10;
        rho = 1.01;

        for eta=[1e-6,1e-5,1e-4,1e-3,1e-2]

            for xi=[0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9]

                for lambda=[1e-4,1e-3,1e-2,0.1,1,10,100]

                    times = zeros(measureCount, 1);

                    for ii=1:1:measureCount
                        tic

                        [M] = USPGE(X,numAnchor,numNearestAnchor);
                        Omega = diag(sum(M, 1));
                        [n,m]=size(M);

                        MM = M' * M;
                        F  = (MM) / Omega * (MM);
                        J  = (M' * ones(n, 1)) * (ones(n, 1)' * M);

                        NegativePart = (1 - lambda) * MM + lambda * F;
                        NegativePart = (NegativePart + NegativePart') / 2;
                        BaseScale = max(eig(NegativePart));

                        Xi_val = xi * BaseScale;

                        E = (lambda - 1) * MM + eta * J + Xi_val * eye(m) - lambda * F;

                        [U,Beta,obj] = SimplexQP_ALM(E,M,class,mu,rho);

                        times(ii) = toc;

                        P= M*U;
                        [~,Res] = max(P');
                        [ACC, NMI, Purity] = ClusteringMeasure(Y+1, Res');

                        ACCs=[ACCs;ACC*100];
                        NMIs=[NMIs;NMI*100];
                        Puritys=[Puritys;Purity*100];

                    end
                    [mean_measure, std_measure] = calc_stats(ACCs, NMIs, Puritys);
                    ACCs=[];
                    NMIs=[];
                    Puritys=[];
                    runtime = mean(times);
                    std_runtime  = std(times);
                    result=[result;mean_measure, std_measure,numAnchor,eta,xi,lambda,runtime,std_runtime];
                    headers = {'Mean_ACC', 'Mean_NMI', 'Mean_Puritys','Std_ACC', 'Std_NMI','Std_Puritys','numAnchor', 'eta', 'xi','lambda', 'runtime','std_runtime'};
                end
            end

        end
    end

    if exist(filename, 'file') % If file exists, delete it
        delete(filename);
    end
    writecell(headers, filename, 'Sheet', 1, 'Range', 'A1');
    writematrix(result, filename, 'Sheet', 1, 'Range', 'A2');
end


function [mean_meaure, std_measure] = calc_stats(ACCs, NMIs, Puritys)
mean_ACC     = mean(ACCs, 1);
std_ACC      = std(ACCs, 1);
mean_NMI     = mean(NMIs, 1);
std_NMI      = std(NMIs, 1);
mean_Purity  = mean(Puritys, 1);
std_Purity   = std(Puritys, 1);
mean_meaure = [mean_ACC, mean_NMI, mean_Purity];
std_measure  = [std_ACC,  std_NMI,  std_Purity];
end
