// Relance depuis Scilab 6.1.1 avec exec("reproduire.sce",-1).
racine=get_absolute_file_path("reproduire.sce");
exec(racine+"contributions/SANI_Anis/poisson1d.sci",-1);
exec(racine+"contributions/LOBA_Axel/chaleurFTCS.sci",-1);
exec(racine+"contributions/LOMPO_Alexis/ondes1d.sci",-1);
sortie=racine+"contributions/SANI_Anis/resultats"+filesep();
if ~isdir(sortie) then mkdir(sortie); end
exec(racine+"contributions/SANI_Anis/analyse.sce",-1);
sortie=racine+"contributions/LOBA_Axel/resultats"+filesep();
if ~isdir(sortie) then mkdir(sortie); end
exec(racine+"contributions/LOBA_Axel/analyse.sce",-1);
sortie=racine+"contributions/LOMPO_Alexis/resultats"+filesep();
if ~isdir(sortie) then mkdir(sortie); end
exec(racine+"contributions/LOMPO_Alexis/analyse.sce",-1);
mprintf("REPRODUCTION_TP03_OK\n");
