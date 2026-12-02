% mainS.m : Figs. S1.1-S1.7 of the Supplementary Information
% mode = 'figures' : plot the figures from the stored results
% mode = 'full'    : rerun the supplementary simulations first, overwriting data
%
% The parameters and networks of the main text (../data/common.mat) and the code in
% ../functions are used throughout. Figs. S1.2 and S1.3 are drawn from the
% main-text results in ../data, so they need no simulation of their own.

clear; close all; clc

mode = 'figures';

suppDir = fileparts(mfilename('fullpath'));
root = fileparts(suppDir);
cd(suppDir)
addpath(fullfile(root,'functions'))

dataDir = fullfile(suppDir,'data');
figDir  = fullfile(suppDir,'figures');
if ~exist(dataDir,'dir'), mkdir(dataDir); end

load(fullfile(root,'data','common.mat'),'par')

%% Fig. S1.1, collapsed state
sup.S1.W    = 51.5;
sup.S1.epsv = [0.10 0.35];
sup.S1.Dv   = linspace(0.001,1,25);

%% Fig. S1.4, states of the landscape
sup.S4.W         = linspace(49,57.2,61);
sup.S4.epsv      = par.epsFig3;
sup.S4.Dv        = [0.001 0.01 0.02 0.04 0.06 0.08 0.1 0.15:0.05:1];
sup.S4.fullFrac  = 0.99;      % vegetated above this fraction of the undisturbed biomass
sup.S4.emptyFrac = 0.01;      % collapsed below this fraction

%% Fig. S1.5, fraction of perturbed patches
sup.S5.eps = 0.35;
sup.S5.Dv  = [0.05 0.35 0.80];
sup.S5.p   = [0.02 0.05 0.10 0.15 0.20 0.25];

%% Fig. S1.6, inter-layer mean degree
sup.S6.kappa     = 4:2:30;
sup.S6.interType = {'GRID','ER','BA'};   % grid, random, scale-free

%% Fig. S1.7, degree-preserving rewiring
sup.S7.interType    = {'BA','GRID4'};    % panels A and B
sup.S7.nRewire      = 10;                % rewired networks per replicate
sup.S7.swapMultiple = 20;                % attempted link swaps per link

save(fullfile(dataDir,'commonS.mat'),'sup')

%% simulations
if ~strcmp(mode,'figures')
    runS1(dataDir)
    runS4(dataDir)
    runS5(dataDir)
    runS6(dataDir)
    runS7(dataDir)
end

%% figures
figS1(dataDir,figDir)
figS2(figDir)
figS3(figDir)
figS4(dataDir,figDir)
figS5(dataDir,figDir)
figS6(dataDir,figDir)
figS7(dataDir,figDir)
