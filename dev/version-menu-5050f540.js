// A version menu in the menu bar, and a notice on docs that aren't for the
// newest release. The published site keeps each version in its own
// directory (dev/, v0.1/, ...) with versions.json at the site root, newest
// release first, then dev. A local build has no versions.json, so it shows
// neither.
(() => {
  // mdBook sets path_to_root on every page. It leads to this version's root.
  const bookRoot = new URL(path_to_root + ".", location.href);
  const siteRoot = new URL("../", bookRoot);
  const version = bookRoot.pathname.split("/").filter(Boolean).pop();
  // The page's path inside its version, so that switching versions opens
  // the same page.
  const page = location.pathname.slice(bookRoot.pathname.length);

  const addMenu = (versions) => {
    const select = document.createElement("select");
    select.id = "version-menu";
    select.setAttribute("aria-label", "Docs version");
    for (const v of versions) {
      select.add(new Option(v.version, v.path, false, v.version === version));
    }
    select.addEventListener("change", () => {
      location.href = new URL(select.value + page, siteRoot).href;
    });
    document.querySelector("#mdbook-menu-bar .right-buttons").prepend(select);
  };

  const addNotice = (newest) => {
    const notice = document.createElement("p");
    notice.id = "version-notice";
    notice.append(
      version === "dev"
        ? "These docs are built from main and may describe changes that aren't released yet. "
        : `These docs are for ${version}, which isn't the newest release. `,
    );
    const link = document.createElement("a");
    link.href = new URL(newest.path + page, siteRoot).href;
    link.textContent = `Read the ${newest.version} docs`;
    notice.append(link, ".");
    document.querySelector("#mdbook-content main").prepend(notice);
  };

  fetch(new URL("versions.json", siteRoot), { cache: "no-cache" })
    .then((response) => (response.ok ? response.json() : Promise.reject()))
    .then((versions) => {
      if (!versions.some((v) => v.version === version)) {
        return;
      }
      addMenu(versions);
      if (versions[0].version !== version) {
        addNotice(versions[0]);
      }
    })
    .catch(() => {});
})();
