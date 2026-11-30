// Lettura dell'output di restG4 con le classi REST.
//
// Uso (dalla cartella con il file .root):
//     restRoot -b -q 'ReadXrays.C("xrays_tpc.root")'
//
// restRoot carica automaticamente le librerie REST, quindi TRestRun,
// TRestGeant4Event e TRestGeant4Metadata sono disponibili senza #include.

void ReadXrays(const char* fileName = "xrays_tpc.root") {
    // 1) Apro il run: TRestRun legge dati + metadata dal file
    TRestRun run(fileName);
    run.PrintMetadata();

    // 2) Recupero i metadata della simulazione: la configurazione RML
    //    è salvata dentro il file
    auto g4md = (TRestGeant4Metadata*)run.GetMetadataClass("TRestGeant4Metadata");
    g4md->PrintMetadata();

    // 3) L'evento in cui verranno caricate le entry
    auto ev = (TRestGeant4Event*)run.GetInputEvent();

    // Stampo per intero il primo evento: tracce, hit, processi fisici
    run.GetEntry(0);
    ev->PrintEvent();

    // 4) Loop sugli eventi
    // Oggetti creati con "new": sopravvivono alla fine della macro,
    // così le finestre restano aperte (oggetti locali verrebbero distrutti all'uscita).
    auto hE = new TH1D("hE", "Energia depositata nel gas;E [keV];Conteggi", 160, 0, 8);
    auto hZ = new TH1D("hZ", "z del primo deposito nel gas;z [mm];Conteggi", 100, -50, 50);
    hE->SetDirectory(nullptr);   // non legare gli istogrammi al file aperto
    hZ->SetDirectory(nullptr);

    Long64_t n = run.GetEntries();
    for (Long64_t i = 0; i < n; i++) {
        run.GetEntry(i);
        hE->Fill(ev->GetSensitiveVolumeEnergy());         // keV
        TVector3 p = ev->GetFirstPositionInVolume(0);     // mm, volume attivo #0 = "gas"
        hZ->Fill(p.Z());
    }
    cout << "Eventi letti: " << n << endl;

    // 5) Fit esponenziale della profondità di assorbimento
    //    La sorgente è a z=+45 mm e i fotoni vanno verso -z
    auto fexp = new TF1("fexp", "[0]*exp((x-45)/[1])", -50, 44);
    fexp->SetParameters(hZ->GetMaximum(), 20);
    hZ->Fit(fexp, "RQ");
    cout << "Lunghezza di attenuazione fittata: " << fexp->GetParameter(1)
         << " +- " << fexp->GetParError(1) << " mm" << endl;

    // 6) Plot
    auto c = new TCanvas("c", "Xrays", 1200, 500);
    c->Divide(2, 1);
    c->cd(1); hE->Draw();
    c->cd(2); hZ->Draw();
    c->SaveAs("xrays_tpc.png");
}