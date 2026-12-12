// Builds Tables_3_4.docx from the Table3_summary_*.csv / Table4_coefs_*.csv
// files in this folder (produced by the manuscript-table blocks in
// UT_Model_KTS6_guzz.R). Re-run any time those CSVs change.
//
// Requires the `docx` npm package: run `npm install docx` from this folder
// once before first use (creates node_modules/ here; not tracked/needed
// beyond local runs).
//
// Usage: node build_tables_doc.js

const fs = require("fs");
const path = require("path");
const {
  Document, Packer, Paragraph, TextRun, Table, TableRow, TableCell,
  WidthType, BorderStyle, AlignmentType, ShadingType, HeadingLevel, PageOrientation
} = require("docx");

const PROJECT_DIR = "K:/public/Sean/BighornSheep/Utah";
const TABLES_DIR = path.join(PROJECT_DIR, "TABLES");
const OUT_PATH = path.join(PROJECT_DIR, "TABLES", "Tables_3_4.docx");

// ---- minimal CSV parser (handles quoted fields, no embedded commas needed here) ----
function parseCSV(text) {
  const lines = text.trim().split(/\r?\n/);
  return lines.map(line => {
    const fields = [];
    let cur = "";
    let inQuotes = false;
    for (let i = 0; i < line.length; i++) {
      const ch = line[i];
      if (inQuotes) {
        if (ch === '"') {
          if (line[i + 1] === '"') { cur += '"'; i++; }
          else inQuotes = false;
        } else cur += ch;
      } else {
        if (ch === '"') inQuotes = true;
        else if (ch === ",") { fields.push(cur); cur = ""; }
        else cur += ch;
      }
    }
    fields.push(cur);
    return fields;
  });
}

function readTable(file) {
  const raw = fs.readFileSync(path.join(TABLES_DIR, file), "utf8");
  const rows = parseCSV(raw);
  const header = rows[0];
  const body = rows.slice(1);
  return { header, body };
}

const table3Pre = readTable("Table3_summary_pre.csv");
const table3Post = readTable("Table3_summary_post.csv");
const table4Pre = readTable("Table4_coefs_pre.csv");
const table4Post = readTable("Table4_coefs_post.csv");

// ---- styling helpers ----
const FONT = "Times New Roman";
const CELL_MARGIN = { top: 60, bottom: 60, left: 100, right: 100 };

const noBorder = { style: BorderStyle.NONE, size: 0, color: "FFFFFF" };
const thinBorder = { style: BorderStyle.SINGLE, size: 4, color: "000000" };
const thickBorder = { style: BorderStyle.SINGLE, size: 8, color: "000000" };

function cellText(text, opts = {}) {
  return new Paragraph({
    alignment: opts.align || AlignmentType.LEFT,
    children: [new TextRun({
      text: String(text),
      font: FONT,
      size: 20, // 10pt
      bold: !!opts.bold,
      italics: !!opts.italics
    })]
  });
}

function makeCell(text, { width, align, bold, italics, borders } = {}) {
  return new TableCell({
    width: { size: width, type: WidthType.DXA },
    margins: CELL_MARGIN,
    borders: borders || { top: noBorder, bottom: noBorder, left: noBorder, right: noBorder },
    children: [cellText(text, { align, bold, italics })]
  });
}

function headerRow(labels, widths) {
  return new TableRow({
    tableHeader: true,
    children: labels.map((lab, i) => makeCell(lab, {
      width: widths[i], bold: true,
      borders: { top: thickBorder, bottom: thinBorder, left: noBorder, right: noBorder }
    }))
  });
}

function groupRow(label, ncols, widths) {
  // full-width label row (bold), spanning visually via a single wide cell
  const totalWidth = widths.reduce((a, b) => a + b, 0);
  return new TableRow({
    children: [new TableCell({
      columnSpan: ncols,
      width: { size: totalWidth, type: WidthType.DXA },
      margins: CELL_MARGIN,
      borders: { top: noBorder, bottom: noBorder, left: noBorder, right: noBorder },
      children: [cellText(label, { bold: true })]
    })]
  });
}

function dataRow(cells, widths, opts = {}) {
  return new TableRow({
    children: cells.map((c, i) => makeCell(c, {
      width: widths[i],
      align: i === 0 ? AlignmentType.LEFT : AlignmentType.CENTER,
      borders: opts.lastRow
        ? { top: noBorder, bottom: thickBorder, left: noBorder, right: noBorder }
        : { top: noBorder, bottom: noBorder, left: noBorder, right: noBorder }
    }))
  });
}

function captionParagraph(label, text, opts = {}) {
  return new Paragraph({
    spacing: { before: 240, after: 120 },
    pageBreakBefore: !!opts.pageBreakBefore,
    children: [
      new TextRun({ text: label + " ", font: FONT, size: 22, bold: true }),
      new TextRun({ text, font: FONT, size: 22 })
    ]
  });
}

// ---- Table 3 ----
const t3Widths = [3600, 2400, 2400, 2400]; // DXA, sums to 10800
const t3HeaderLabels = ["Habitat Characteristic", "MT", "AZ", "Background"];

const table3Rows = [
  headerRow(t3HeaderLabels, t3Widths),
  groupRow("Pre-parturition", t3Widths.length, t3Widths),
  ...table3Pre.body.map((r, i) => dataRow(r, t3Widths, { lastRow: false })),
  groupRow("Post-parturition", t3Widths.length, t3Widths),
  ...table3Post.body.map((r, i, arr) => dataRow(r, t3Widths, { lastRow: i === arr.length - 1 }))
];

const table3 = new Table({
  width: { size: t3Widths.reduce((a, b) => a + b, 0), type: WidthType.DXA },
  columnWidths: t3Widths,
  rows: table3Rows
});

// ---- Table 4 ----
const t4Widths = [2600, 2100, 2100, 2100, 2100]; // sums to 11000
const t4HeaderLabels = ["Variable", "MT (RSF)", "AZ (RSF)", "MT − AZ (RSF)", "LDA"];

const table4Rows = [
  headerRow(t4HeaderLabels, t4Widths),
  groupRow("Pre-parturition", t4Widths.length, t4Widths),
  ...table4Pre.body.map(r => dataRow(r, t4Widths, { lastRow: false })),
  groupRow("Post-parturition", t4Widths.length, t4Widths),
  ...table4Post.body.map((r, i, arr) => dataRow(r, t4Widths, { lastRow: i === arr.length - 1 }))
];

const table4 = new Table({
  width: { size: t4Widths.reduce((a, b) => a + b, 0), type: WidthType.DXA },
  columnWidths: t4Widths,
  rows: table4Rows
});

// ---- Document ----
const doc = new Document({
  sections: [{
    properties: {
      page: { size: { width: 12240, height: 15840, orientation: PageOrientation.LANDSCAPE }, margin: { top: 1440, bottom: 1440, left: 1440, right: 1440 } }
    },
    children: [
      captionParagraph(
        "Table 2.",
        "Mean (SD) of raw habitat covariates at used locations for the Montana (MT; n = 20) and Arizona " +
        "(AZ; n = 18) ecotypes of female bighorn sheep, and at background (available) locations sampled " +
        "from a single availability area shared by both ecotypes, on Antelope Island, Utah, USA, 2020\u20132023, " +
        "during the pre-parturition (ordinal day 65\u201396) and post-parturition (ordinal day 129\u2013160) periods."
      ),
      table3,
      captionParagraph(
        "Table 3.",
        "Coefficient estimates (\u03B2, bootstrap mean) and 95% confidence intervals (in parentheses) from " +
        "resource selection functions for the Montana (MT) and Arizona (AZ) ecotypes, and from the logistic " +
        "discriminant analysis (LDA) distinguishing Arizona from Montana used locations, for female bighorn " +
        "sheep on Antelope Island, Utah, USA, 2020\u20132023, during the pre-parturition and post-parturition " +
        "periods. Uncertainty was estimated by bootstrap resampling of individuals (500 iterations); asterisks " +
        "(*) denote estimates whose 95% CI excludes zero. The “MT − AZ” column is the difference between the " +
        "ecotype-specific RSF coefficients, computed within each bootstrap replicate, with its 95% interval; " +
        "an asterisk indicates that the ecotypes differ (interval excludes zero).",
        { pageBreakBefore: true }
      ),
      table4
    ]
  }]
});

Packer.toBuffer(doc).then(buffer => {
  fs.mkdirSync(path.dirname(OUT_PATH), { recursive: true });
  fs.writeFileSync(OUT_PATH, buffer);
  console.log("Wrote " + OUT_PATH);
});
