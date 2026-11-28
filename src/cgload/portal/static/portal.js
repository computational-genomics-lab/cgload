/* cgload portal: starts the genome browser where a page has one, and on the
   BLAST page lets the blastn task be chosen only when the program is blastn.
   Loaded as a file of the portal itself: the pages carry no inline script. */
(function () {
  "use strict";
  function start() {
    var element = document.getElementById("igv");
    if (!element || typeof igv === "undefined") {
      return;
    }
    var data = element.dataset;
    var options = {
      reference: { id: data.name, name: data.name, fastaURL: data.fasta, indexURL: data.fai },
      locus: data.locus,
      loadDefaultGenomes: false,
      showSampleNames: false,
      search: { url: data.locate, type: "json", coords: 1, timeout: 5000 },
      tracks: []
    };
    if (data.gff && data.tbi) {
      options.tracks.push({
        name: "Annotation, as stored by cgload",
        type: "annotation",
        format: "gff3",
        url: data.gff,
        indexURL: data.tbi,
        displayMode: "EXPANDED",
        height: 320,
        visibilityWindow: 2000000
      });
    }
    igv.createBrowser(element, options).catch(function (error) {
      element.textContent = "The genome browser could not start: " + error;
    });
  }
  function blastForm() {
    var form = document.querySelector("form.blast");
    if (!form) {
      return;
    }
    var program = form.querySelector("select[name=program]");
    var task = form.querySelector("select[name=task]");
    if (!program || !task) {
      return;
    }
    // A disabled menu is not sent; the server uses blastn's default task then.
    function follow() {
      task.disabled = program.value !== "blastn";
    }
    program.addEventListener("change", follow);
    follow();
  }
  function ready() {
    start();
    blastForm();
  }
  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", ready);
  } else {
    ready();
  }
})();
