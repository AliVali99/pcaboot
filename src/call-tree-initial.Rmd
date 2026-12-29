# Çağrı Ağacı (Call Tree)

`boot_loadings` paketinin tüm fonksiyon hiyerarşisi.

## Tam ağaç

```mermaid
flowchart TD
    subgraph L0["KULLANICI"]
        U["Kullanıcı"]
    end

    subgraph L1["DIŞA AÇIK METOTLAR"]
        BL["boot_loadings()"]
        PR["print.boot_loadings()"]
        SM["summary.boot_loadings()"]
        PL["plot.boot_loadings()"]
        RP["report.boot_loadings()"]
    end

    subgraph L2["İÇ YARDIMCILAR"]
        IN[".impute_na()"]
        RL[".rotate_loadings()"]
        T1[".top_loadings_df()"]
        T2[".component_summary_df()"]
        T3[".significant_df()"]
        T4[".unstable_df()"]
        T5[".interpret_lines()"]
        G1[".plot_top_loadings()"]
        G2[".plot_component_summary()"]
        G3[".plot_significant()"]
        G4[".plot_unstable()"]
    end

    subgraph L3["FONKSİYON İÇİ YARDIMCILAR"]
        PK["pick()"]
        TL["to_long_df()"]
        PS["plot_scree()"]
        PLO["plot_loadings()"]
        PSI["plot_sign()"]
        PCI["plot_ci()"]
        PBI["plot_biplot()"]
    end

    subgraph L4["DIŞ PAKETLER"]
        ST["stats"]
        VI["VIM"]
        MI["mice"]
        GG["ggplot2"]
        GR["grid"]
        PW["patchwork"]
        BS["base"]
    end

    U --> BL
    U --> PR
    U --> SM
    U --> PL
    U --> RP

    BL --> IN
    BL --> RL
    BL --> ST

    IN --> VI
    IN --> MI
    IN --> ST
    RL --> ST

    PR --> BS
    PR -.->|plot=TRUE| PL

    SM --> T1
    SM --> T2
    SM --> T3
    SM --> T4
    SM --> T5
    SM -.->|plot_top=TRUE| G1
    SM -.->|plot_component=TRUE| G2
    SM -.->|plot_significant=TRUE| G3
    SM -.->|plot_unstable=TRUE| G4
    SM -.->|plot=TRUE| PL

    G1 --> T1
    G2 --> T2
    G1 --> GG
    G2 --> GG
    G3 --> GG
    G4 --> GG

    PL --> PK
    PL --> TL
    PL --> PS
    PL --> PLO
    PL --> PSI
    PL --> PCI
    PL --> PBI
    PL --> GG
    PL --> GR
    PL --> PW

    RP --> SM
    RP --> PL

    classDef exported fill:#B2182B,stroke:#7a0f1a,color:#fff
    classDef internal fill:#2166AC,stroke:#0f3d6b,color:#fff
    classDef inner fill:#92C5DE,stroke:#0f3d6b,color:#000
    classDef ext fill:#F7F7F7,stroke:#888,color:#000
    classDef user fill:#FFD92F,stroke:#b8860b,color:#000

    class BL,PR,SM,PL,RP exported
    class IN,RL,T1,T2,T3,T4,T5,G1,G2,G3,G4 internal
    class PK,TL,PS,PLO,PSI,PCI,PBI inner
    class ST,VI,MI,GG,GR,PW,BS ext
    class U user
```

## Katman açıklaması

| Renk | Katman | Örnek |
|---|---|---|
| 🟡 Sarı | Kullanıcı | — |
| 🔴 Kırmızı | Dışa açık metotlar | `boot_loadings()`, `summary.boot_loadings()` |
| 🔵 Koyu mavi | İç yardımcılar | `.impute_na()`, `.top_loadings_df()` |
| 🩵 Açık mavi | `plot` içi yardımcılar | `pick()`, `plot_scree()` |
| ⚪ Gri | Dış paketler | `ggplot2`, `stats`, `VIM` |

## “Kim kimin içinde” tablosu

| İçerik | Hangi metodun içinde |
|---|---|
| `.impute_na()` | `boot_loadings()` |
| `.rotate_loadings()` | `boot_loadings()` |
| `prcomp()`, `sample()`, `quantile()` | `boot_loadings()` |
| `.top_loadings_df()` | `summary.boot_loadings()` |
| `.component_summary_df()` | `summary.boot_loadings()` |
| `.significant_df()` | `summary.boot_loadings()` |
| `.unstable_df()` | `summary.boot_loadings()` |
| `.interpret_lines()` | `summary.boot_loadings()` |
| `.plot_top_loadings()` | `summary.boot_loadings()` (`plot_top=TRUE`) |
| `.plot_component_summary()` | `summary.boot_loadings()` (`plot_component=TRUE`) |
| `.plot_significant()` | `summary.boot_loadings()` (`plot_significant=TRUE`) |
| `.plot_unstable()` | `summary.boot_loadings()` (`plot_unstable=TRUE`) |
| `pick()`, `to_long_df()` | `plot.boot_loadings()` |
| `plot_scree()`, `plot_loadings()`, `plot_sign()` | `plot.boot_loadings()` |
| `plot_ci()`, `plot_biplot()` | `plot.boot_loadings()` |
| `summary.boot_loadings()` | `report.boot_loadings()` (`table=TRUE`) |
| `plot.boot_loadings()` | `report.boot_loadings()` (`plot=TRUE`) |
