for (const section of document.querySelectorAll(".catalogue")) {
  const rows = JSON.parse(section.querySelector('script[type="application/json"]').textContent);
  const fields = Object.keys(rows[0]);
  const controls = section.querySelector(".catalogue-controls");
  const input = controls.querySelector("input");
  const status = controls.querySelector('[role="status"]');
  const previous = controls.querySelector("[data-previous]");
  const next = controls.querySelector("[data-next]");
  const table = section.querySelector(".table-scroll");
  const body = table.querySelector("tbody");
  const headers = Array.from(table.querySelectorAll("[data-sort]"));
  const collator = new Intl.Collator(undefined, { numeric: true, sensitivity: "base" });
  const pageSize = 15;
  const format = new Intl.NumberFormat(undefined, { maximumFractionDigits: 2 });
  let page = 0;
  let order = null;
  let direction = 1;

  function draw() {
    const terms = input.value.toLocaleLowerCase().trim().split(/\s+/);
    const matches = rows.filter(row => {
      const text = Object.values(row).filter(value => value != null).join(" ").toLocaleLowerCase();
      return terms.every(term => text.includes(term));
    });
    if (order) {
      matches.sort((a, b) => {
        const left = a[order];
        const right = b[order];
        if (left == null || left === "") return right == null || right === "" ? 0 : 1;
        if (right == null || right === "") return -1;
        const comparison = typeof left === "number" && typeof right === "number"
          ? left - right : collator.compare(String(left), String(right));
        return direction * comparison;
      });
    }
    const start = page * pageSize;
    body.replaceChildren();
    for (const row of matches.slice(start, start + pageSize)) {
      const tr = document.createElement("tr");
      for (const field of fields) {
        const cell = document.createElement("td");
        const value = row[field];
        cell.textContent = typeof value === "number" ? format.format(value) : (value || "—");
        tr.append(cell);
      }
      body.append(tr);
    }
    previous.disabled = page === 0;
    next.disabled = start + pageSize >= matches.length;
    status.textContent = matches.length
      ? `${start + 1}–${Math.min(start + pageSize, matches.length)} of ${matches.length} rows`
      : "No matching rows";
    for (const header of headers) {
      header.parentElement.removeAttribute("aria-sort");
      if (header.dataset.sort === order)
        header.parentElement.setAttribute("aria-sort", direction === 1 ? "ascending" : "descending");
    }
  }

  input.addEventListener("input", () => { page = 0; draw(); });
  previous.addEventListener("click", () => { page -= 1; draw(); });
  next.addEventListener("click", () => { page += 1; draw(); });
  for (const header of headers) header.addEventListener("click", () => {
    const field = header.dataset.sort;
    direction = order === field ? -direction : 1;
    order = field;
    page = 0;
    draw();
  });
  draw();
  controls.hidden = false;
  table.hidden = false;
}
