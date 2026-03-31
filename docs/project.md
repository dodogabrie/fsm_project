# FSM Project — Flow Cytometry

## Info Progetto

| | |
|---|---|
| **Corso** | Foundations of Statistical Modelling (FSM 2025-26) |
| **Docenti** | Prof. Monia Lupparelli, Prof. Alessandra Mattei |
| **Dataset** | Sachs et al. (2005) — `flow_data.RData` |
| **Dimensioni** | 1766 osservazioni (853 obs + 913 int), 11 proteine + treat |
| **Formato report** | Libero |
| **Presentazione** | Orale, 15 minuti con slide |
| **Consegna** | Email a entrambe le prof, almeno 3 giorni prima dell'orale |

## Domanda di Ricerca

> "Recovering causal structure in protein signaling networks: how does interventional data resolve the ambiguities of observational structure learning?"

## File del Progetto

| File | Descrizione |
|------|-------------|
| **Materiale docente** | |
| `FSM25-26.R` | Script starter (carica i 3 dataset) |
| `flow_data.RData` | Dataset flow cytometry |
| `Sachs et al. 2005.pdf` | Paper originale (ground truth) |
| `Graphical-Models-with-R.pdf` | Libro di riferimento (Hojsgaard et al.) |
| `causaldata.pdf` | Documentazione pacchetto causaldata |
| `Martin et al. 2007.html` | Paper supplementare |
| **Nostri file** | |
| `analysis.R` | Script R principale (EDA + structure learning + confronti) |
| `HOWTO.html` | Guida dettagliata allo script (in italiano) |
| `install_packages.sh` | Installazione pacchetti CRAN |
| `install_bioc.sh` | Installazione pacchetti Bioconductor |
| **Da creare** | |
| `report.*` | Report scritto (formato da decidere) |
| `slides.*` | Presentazione orale |

---

## Indice del Report

### 1. Introduzione
- 1.1 Contesto biologico: le reti di segnalazione proteica
- 1.2 Il problema: ricostruire la rete causale dai dati
- 1.3 Domanda di ricerca
- 1.4 Struttura del report

### 2. Dati
- 2.1 Descrizione del dataset (Sachs et al. 2005)
- 2.2 Le 11 proteine misurate e il loro ruolo biologico
- 2.3 Condizione osservazionale vs interventionale (PKC)
- 2.4 Sommario statistico

### 3. Analisi Esplorativa
- 3.1 Distribuzioni delle abbondanze proteiche
- 3.2 Trasformazione logaritmica e valutazione di normalità
- 3.3 Correlazioni tra proteine: osservazionale vs interventionale
- 3.4 Prime evidenze di struttura di dipendenza

### 4. La Rete Ground Truth
- 4.1 La rete di consenso di Sachs et al. (17 archi)
- 4.2 Principali vie di segnalazione (PKA, PKC, PLCg)
- 4.3 Visualizzazione del DAG di riferimento

### 5. Metodi
- 5.1 Modelli grafici e reti bayesiane: cenni teorici
- 5.2 Algoritmo PC (constraint-based)
  - 5.2.1 Test di indipendenza condizionale
  - 5.2.2 Costruzione dello scheletro
  - 5.2.3 Orientamento degli archi e CPDAG
  - 5.2.4 Classi di equivalenza di Markov e ambiguità
- 5.3 Hill-Climbing (score-based)
  - 5.3.1 Funzione di punteggio BIC
  - 5.3.2 Procedura di ricerca
- 5.4 Tabu Search
- 5.5 Metriche di confronto (TP, FP, FN, precisione, recall)

### 6. Risultati: Dati Osservazionali
- 6.1 Algoritmo PC — CPDAG osservazionale
- 6.2 Hill-Climbing — DAG osservazionale
- 6.3 Tabu Search — DAG osservazionale
- 6.4 Confronto con la ground truth

### 7. Risultati: Dati Interventionali
- 7.1 Algoritmo PC — CPDAG interventionale
- 7.2 Hill-Climbing — DAG interventionale
- 7.3 Tabu Search — DAG interventionale
- 7.4 Confronto con la ground truth

### 8. Risultati: Dati Combinati
- 8.1 Structure learning sull'intero dataset
- 8.2 Confronto con le analisi separate

### 9. Risoluzione delle Ambiguità
- 9.1 Archi non orientati nel CPDAG osservazionale
- 9.2 Archi risolti nel CPDAG interventionale
- 9.3 Tabella riassuntiva: risolti, non risolti, assenti
- 9.4 Interpretazione biologica: il ruolo dell'intervento su PKC

### 10. Analisi di Sensibilità
- 10.1 Effetto del livello alpha sull'algoritmo PC
- 10.2 Numero di archi e ambiguità al variare di alpha
- 10.3 Robustezza dei risultati

### 11. Discussione
- 11.1 Sintesi dei risultati principali
- 11.2 Confronto tra metodi: constraint-based vs score-based
- 11.3 Valore aggiunto dei dati interventionali
- 11.4 Limitazioni dello studio
- 11.5 Possibili estensioni

### 12. Conclusioni

### Riferimenti Bibliografici

### Appendice
- A.1 Script R completo
- A.2 Tabelle supplementari
