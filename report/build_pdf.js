// Render report.html and prompts.html to PDF with headless Chromium.
// Usage (from the repository root): node report/build_pdf.js
// Needs network access to Google Fonts (Noto Sans KR, Noto Serif KR).
const path = require('path');
const { chromium } = require('playwright');

const docs = [
  ['report.html', 'report.pdf'],
  ['prompts.html', 'prompt_summary.pdf'],
];

(async () => {
  const browser = await chromium.launch();
  const page = await browser.newPage();
  for (const [src, out] of docs) {
    await page.goto('file://' + path.join(__dirname, src), { waitUntil: 'networkidle' });
    await page.evaluate(() => document.fonts.ready);
    const families = await page.evaluate(() =>
      [...document.fonts].filter(f => f.status === 'loaded').map(f => f.family));
    if (!families.some(f => f.includes('Noto'))) throw new Error(src + ': web fonts did not load');
    await page.pdf({
      path: path.join(__dirname, out),
      format: 'A4',
      printBackground: true,
      preferCSSPageSize: true,
      displayHeaderFooter: true,
      headerTemplate: '<span></span>',
      footerTemplate: '<div style="width:100%;text-align:center;font-size:7.5pt;color:#5a6474;font-family:sans-serif"><span class="pageNumber"></span> / <span class="totalPages"></span></div>',
    });
    console.log('wrote', out);
  }
  await browser.close();
})();
