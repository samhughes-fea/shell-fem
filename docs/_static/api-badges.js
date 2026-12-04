// Copy each API object's coloured kind label (custom.css, api_kinds.py) into the
// "On this page" contents, so the list can be scanned by kind as the page can.
document.addEventListener("DOMContentLoaded", () => {
  document.querySelectorAll(".toc-tree a[href^='#']").forEach((link) => {
    const id = decodeURIComponent(link.getAttribute("href").slice(1));
    const target = id && document.getElementById(id);
    if (!target || link.querySelector(".sf-badge")) return;
    let badge;
    if (target.matches("dt.sig")) {
      const dl = target.closest("dl.py");
      const style = dl && getComputedStyle(dl);
      const label = style && style.getPropertyValue("--sf-label").trim().replace(/^"|"$/g, "");
      if (!label) return;
      badge = document.createElement("span");
      badge.className = "sf-badge";
      badge.style.setProperty("--sf-badge", style.getPropertyValue("--sf-badge"));
      badge.textContent = label;
    } else {
      const heading = target.querySelector(":scope > h1, :scope > h2, :scope > h3");
      const own = heading && heading.querySelector(".sf-badge");
      if (!own) return;
      badge = own.cloneNode(true);
    }
    link.prepend(badge);
  });
});
