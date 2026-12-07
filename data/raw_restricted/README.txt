Restricted raw data files are intentionally omitted from this public release.
After obtaining access from the Zhejiang Provincial CDC / participating hospitals,
place the following 5 workbooks into this directory before running `Rscript --vanilla run.R all`:
  1. SARI_ILI_data.xlsx
  2. 浙江省人口-年龄数据.xlsx
  3. 年出生死亡率.xlsx
  4. RSV住院费用.xlsx
  5. RSV门诊费用.xlsx

To verify software setup and run an end-to-end synthetic smoke test without restricted data:
  Rscript --vanilla run.R check
  Rscript --vanilla run.R demo
