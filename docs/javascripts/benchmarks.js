// Wrapped in a function: top-level names would collide with other scripts on the page.
(() => {
  const BUCKET = "https://openstack.cebitec.uni-bielefeld.de:8080/toolkit-dev-benchmark";

  async function list(prefix) {
    const response = await fetch(`${BUCKET}?${new URLSearchParams({ "list-type": "2", prefix, delimiter: "/" })}`);
    if (!response.ok) throw new Error(`HTTP ${response.status}`);
    const xml = await response.text();
    // shortcut: no paging, one listing holds 1000 entries; add continuation-token handling beyond that
    if (xml.includes("<IsTruncated>true")) throw new Error("listing truncated");
    return [...xml.matchAll(/<(?:Key|Prefix)>([^<]+)</g)]
      .map((m) => m[1])
      .filter((name) => /^[\w./-]*$/.test(name)); // names go into innerHTML
  }

  function newestFirst(a, b) {
    const [baseA, rcA] = a.split("-");
    const [baseB, rcB] = b.split("-");
    const numeric = (x, y) => y.localeCompare(x, undefined, { numeric: true });
    return numeric(baseA, baseB) || (!rcA ? -1 : !rcB ? 1 : numeric(rcA, rcB));
  }

  async function releaseRow(version) {
    const keys = await list(`${version}/logs/`);
    const links = ["report", "timeline", "trace"].map((kind) => {
      const latest = keys.filter((k) => k.startsWith(`${version}/logs/${kind}.`)).sort().pop();
      return latest ? `<a href="${BUCKET}/${encodeURI(latest)}">${kind}</a>` : "-";
    });
    return `<tr>${[version, ...links].map((cell) => `<td>${cell}</td>`).join("")}</tr>`;
  }

  async function benchmarkTable(element) {
    try {
      const versions = (await list(""))
        .filter((p) => /^\d+\.\d+\.\d+(-[\w.]+)?\/$/.test(p))
        .map((p) => p.slice(0, -1))
        .sort(newestFirst);
      const rows = await Promise.all(versions.map(releaseRow));
      element.innerHTML = `<table><thead><tr><th>Release</th><th>Report</th><th>Timeline</th><th>Trace</th></tr></thead><tbody>${rows.join("")}</tbody></table>`;
    } catch (error) {
      element.textContent = `The benchmark list could not be loaded (${error.message}).`;
    }
  }

  const target = document.getElementById("benchmark-table");
  if (target) benchmarkTable(target);
})();
