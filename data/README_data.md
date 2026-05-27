# Data Description

This folder contains the two processed datasets used in the empirical
illustrations. Both are balanced panels constructed from publicly available
sources.

---

## Dataset 1: `PWT_savings_clean.csv`

Cross-country savings rates and income, used in the savings application.

### Variables

| Column | Variable | Unit | Notes |
|--------|----------|------|-------|
| countrycode | ISO three-letter country code | — | Panel identifier |
| country | Country name | — | |
| year | Year | — | 2000 to 2019 |
| rgdpe | Real GDP, expenditure side | millions of 2017 US dollars | From PWT |
| rgdpo | Real GDP, output side | millions of 2017 US dollars | From PWT |
| pop | Population | millions | From PWT |
| csh_i | Investment share of GDP (savings proxy) | fraction | Dependent variable |
| hc | Human capital index | index | From PWT |
| ctfp | Total factor productivity relative to United States | ratio | From PWT |
| gdp_pc | Real GDP per capita (rgdpe divided by pop) | millions of US dollars per million population | Constructed |

### Sample

- Units: 176 countries
- Time period: 2000 to 2019
- Frequency: annual
- Panel: balanced

In the estimation the dependent variable is the investment share `csh_i`, and
the regressor is the logarithm of real GDP per capita `gdp_pc`.

### Source and Download Instructions

- Source: Penn World Table version 11.0
- URL: https://www.rug.nl/ggdc/productivity/pwt/
- Instructions: download the full Penn World Table version 11.0 Excel file from
  the link above, select the columns listed in the table, restrict to the years
  2000 to 2019, drop observations with non-positive or implausible investment
  shares, and keep only countries observed in every year to obtain a balanced
  panel.

---

## Dataset 2: `democracy_5yr_clean.csv`

Cross-country income and democracy, used in the democracy application.

### Variables

| Column | Variable | Unit | Notes |
|--------|----------|------|-------|
| code | ISO three-letter country code | — | Panel identifier |
| country | Country name | — | |
| year | Five-year period end year | — | 1960, 1965, ..., 2000 |
| fhpolrigaug | Freedom House democracy index, augmented | 0 to 1 | Dependent variable |
| lrgdpch | Log real GDP per capita | log of constant US dollars | Regressor |
| polity4 | Polity IV combined score | minus 10 to plus 10 | Auxiliary |
| education | Average years of schooling | years | Auxiliary |
| nsave | National savings rate | fraction | Auxiliary |

### Sample

- Units: 56 countries
- Time period: 1960 to 2000, five-year intervals (nine periods)
- Frequency: five-year
- Panel: balanced

In the estimation the dependent variable is the democracy index
`fhpolrigaug`, and the regressor is the log real GDP per capita `lrgdpch`.

### Source and Download Instructions

- Source: Acemoglu, Johnson, Robinson and Yared (2008), Income and Democracy,
  American Economic Review, 98(3), 808 to 842, replication data archive.
- URL: https://economics.mit.edu/people/faculty/daron-acemoglu/data-archive
- Instructions: download the income and democracy replication dataset, use the
  five-year panel sheet, keep the balanced sample of countries observed in every
  five-year period from 1960 to 2000, and retain the variables listed above.

---

## Notes

- Both panels are balanced; countries with any missing observation in the
  relevant window were dropped during cleaning.
- All monetary variables are in real terms as provided by the original sources.
- The processed files in this folder are ready to use directly with the
  estimation scripts in `code/`.
