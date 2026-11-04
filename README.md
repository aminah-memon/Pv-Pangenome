# PvPan: *P. vivax* pangenome construction and analysis pipeline

This pangenome was constructed primarily using *Plasmodium vivax* assemblies, alongside closely related *Plasmodium* species to capture 
broader evolutionary variance and outgroup structural dynamics. These include *P. cynmolgi* and *P. simium* assemblies. The PvP01 assembly was used as the backbone.

## Background

### Iteration 1:
An initial iteration of the pangenome was constructed using a 21-assembly dataset (**see Table 1**). 
However, zero aligned bases across several assemblies was found.

**Table 1. The 21 assemblies used to construct the initial pangenome**
| Species | Country | GenBank Assembly ID | Completed % | Fragmented % | Missing % |
| :--- | :--- | :--- | :---: | :---: | :---: |
| *P. coatneyi* | Malaysia | GCA_001680005.1 | 98.7 | 0.1 | 1.2 |
| *P. coatneyi* | N/A | GCA_000725905.1 | 98.5 | 0.1 | 1.4 |
| *P. cynomolgi* | Malaysia | GCA_058584565.1 | 98.8 | 0 | 1.2 |
| *P. cynomolgi* | Sri Lanka | GCA_058640685.1 | 98.3 | 0.4 | 1.3 |
| *P. cynomolgi* | India | GCA_900180395.1 | 98.9 | 0 | 1.1 |
| *P. cynomolgi* | Malaysia | GCA_030321355.1 | 98.8 | 0 | 1.2 |
| *P. knowlesi* | Malaysia | GCA_000006356.2 | 98.6 | 0 | 1.4 |
| *P. knowlesi* | Malaysia | GCA_900162085.1 | 98.5 | 0 | 1.5 |
| *P. knowlesi* | Malaysia | GCA_023845545.1 | 98.7 | 0 | 1.3 |
| *P. knowlesi* | Malaysia | GCA_023845535.1 | 98.7 | 0 | 1.3 |
| *P. malariae* | Uganda | GCA_900090045.1 | 98.7 | 0 | 1.3 |
| *P. ovalecurtisi* | Sudan | GCA_060229945.1 | 97.8 | 0.3 | 1.9 |
| *P. ovalewallikeri* | Nigeria | GCA_060229945.1 | 97.6 | 0.4 | 2.1 |
| *P. simium* | Brazil | GCA_050575225.1 | 98.3 | 0.3 | 1.4 |
| *P. vivax* | El Salvador | GCA_000002415.2 | 99 | 0 | 1 |
| *P. vivax* | Papua Indonesia | GCA_900093555 | 98.8 | 0 | 1.2 |
| *P. vivax* | Myanmar | GCA_014843935.1 | 98.8 | 0.1 | 1.2 |
| *P. vivax* | Myanmar | GCA_014843945.1 | 98.7 | 0.1 | 1.2 |
| *P. vivax* | China | GCA_900093535.1 | 98.8 | 0 | 1.2 |
| *P. vivax* | India | GCA_900178095.1 | 98.8 | 0 | 1.2 |
| *P. vivax* | Thailand | GCA_900093545.1 | 98.6 | 0 | 1.4 |

### Iteration 2:
A second iteration of the pangenome was constructed using an 11-assembly dataset (**see Table 2**).

**Table 2. The 11 assemblies used to construct the second pangenome**
| Species | Country | GenBank Assembly ID |
| :--- | :--- | :--- | 
| *P. cynomolgi* | Sri Lanka | GCA_058640685.1 | 
| *P. cynomolgi* | India | GCA_900180395.1 | 
| *P. cynomolgi* | Malaysia | GCA_030321355.1 | 
| *P. simium* | Brazil | GCA_050575225.1 | 
| *P. vivax* | El Salvador | GCA_000002415.2 | 
| *P. vivax* | Papua Indonesia | GCA_900093555 | 
| *P. vivax* | Myanmar | GCA_014843935.1 | 
| *P. vivax* | Myanmar | GCA_014843945.1 | 
| *P. vivax* | China | GCA_900093535.1 | 
| *P. vivax* | India | GCA_900178095.1 | 
| *P. vivax* | Thailand | GCA_900093545.1 | 
