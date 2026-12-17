import Cocoa
import WebKit

final class ToolTab: NSView {
 let id: Int
 var onSelect: ((Int) -> Void)?
 var onClose: ((Int) -> Void)?
 var onDrag: ((Int, NSPoint) -> Void)?
 private let titleField: NSTextField
 init(id: Int, title: String) {
  self.id = id
  titleField = NSTextField(labelWithString: title)
  super.init(frame: .zero)
  wantsLayer = true
  layer?.cornerRadius = 7
  toolTip = "Drag to reorder tabs"
  titleField.font = .systemFont(ofSize: 13, weight: .medium)
  titleField.translatesAutoresizingMaskIntoConstraints = false
  addSubview(titleField)
  var constraints = [titleField.leadingAnchor.constraint(equalTo: leadingAnchor, constant: 12), titleField.centerYAnchor.constraint(equalTo: centerYAnchor), heightAnchor.constraint(equalToConstant: 27)]
  if id == -1 {
   constraints.append(titleField.trailingAnchor.constraint(equalTo: trailingAnchor, constant: -12))
  } else {
   let close = NSButton(title: "×", target: self, action: #selector(closeTab))
   close.isBordered = false
   close.font = .systemFont(ofSize: 17)
   close.toolTip = "Close \(title) tab"
   close.translatesAutoresizingMaskIntoConstraints = false
   addSubview(close)
   constraints += [close.leadingAnchor.constraint(equalTo: titleField.trailingAnchor, constant: 5), close.trailingAnchor.constraint(equalTo: trailingAnchor, constant: -5), close.centerYAnchor.constraint(equalTo: centerYAnchor), close.widthAnchor.constraint(equalToConstant: 20)]
  }
  NSLayoutConstraint.activate(constraints)
 }
 required init?(coder: NSCoder) { fatalError("init(coder:) has not been implemented") }
 func setSelected(_ selected: Bool) {
  layer?.backgroundColor = (id == -1 ? NSColor(calibratedRed: 0.96, green: 0.77, blue: 0.28, alpha: 1) : selected ? NSColor(calibratedWhite: 0.33, alpha: 1) : NSColor(calibratedWhite: 0.20, alpha: 1)).cgColor
  titleField.textColor = id == -1 ? .black : .white
  alphaValue = selected ? 1 : 0.78
 }
 override func mouseDown(with event: NSEvent) { onSelect?(id) }
 override func mouseDragged(with event: NSEvent) { onDrag?(id, event.locationInWindow) }
 @objc private func closeTab() { onClose?(id) }
}

class AppDelegate: NSObject, NSApplicationDelegate, WKUIDelegate, WKNavigationDelegate, WKDownloadDelegate, WKScriptMessageHandler {
 var window: NSWindow!
 var views: [WKWebView] = []
 var host = NSView()
 var home = WorkflowHome()
 var candidateLoading = NSTextField(labelWithString:"Starting Candidate List Maker…")
 var candidateReady = false
 var tabs = NSStackView()
 var tabItems: [Int: ToolTab] = [:]
 var order = [-1]
 var selectedTool = -1
 var urls: [Int:URL] = [:]
 var loaded: Set<Int> = []
 var process: Process?
 var buffer = Data()
 var downloads: [WKDownload] = []
 let titles = ["Candidate List Maker", "Range File Maker", "Add Background", "Isotope Deconvolution", "3D Atomic Reconstruction"]
 func applicationDidFinishLaunching(_ notification: Notification) {
  let menu = NSMenu(); let item = NSMenuItem(); menu.addItem(item)
  let appMenu = NSMenu(); appMenu.addItem(withTitle: "Quit APTpy", action: #selector(NSApplication.terminate(_:)), keyEquivalent: "q"); item.submenu = appMenu
  let edit = NSMenuItem(); menu.addItem(edit); let em = NSMenu(title: "Edit"); edit.submenu = em
  for (title,action,key) in [("Copy","copy:","c"),("Paste","paste:","v"),("Cut","cut:","x"),("Select All","selectAll:","a"),("Undo","undo:","z")] { em.addItem(withTitle:title,action:Selector(action),keyEquivalent:key) }
  NSApp.mainMenu = menu
  window = NSWindow(contentRect: NSRect(x:0,y:0,width:1380,height:900),styleMask:[.titled,.closable,.miniaturizable,.resizable],backing:.buffered,defer:false)
  window.title = "APTpy V1.0.80"; window.minSize = NSSize(width:900,height:600); window.center()
  let content = window.contentView!
  tabs.orientation = .horizontal; tabs.spacing = 4
  tabs.translatesAutoresizingMaskIntoConstraints = false; content.addSubview(tabs)
  addTab(-1)
  host.translatesAutoresizingMaskIntoConstraints = false; content.addSubview(host)
  NSLayoutConstraint.activate([tabs.topAnchor.constraint(equalTo:content.topAnchor,constant:12),tabs.centerXAnchor.constraint(equalTo:content.centerXAnchor),host.topAnchor.constraint(equalTo:tabs.bottomAnchor,constant:12),host.bottomAnchor.constraint(equalTo:content.bottomAnchor),host.leadingAnchor.constraint(equalTo:content.leadingAnchor),host.trailingAnchor.constraint(equalTo:content.trailingAnchor)])
  for i in 0..<5 {
   let configuration = WKWebViewConfiguration()
   configuration.userContentController.addUserScript(WKUserScript(source: moduleBackgroundScript(i), injectionTime: .atDocumentEnd, forMainFrameOnly: false))
   if i == 0 { configuration.userContentController.add(self, name:"candidateReady") }
   if i == 3 { configuration.userContentController.add(self, name:"aptpyChooseFile") }
   let web = WKWebView(frame:.zero, configuration:configuration); web.uiDelegate = self; web.navigationDelegate = self; web.setValue(false, forKey: "drawsBackground"); web.translatesAutoresizingMaskIntoConstraints = false;host.addSubview(web)
   NSLayoutConstraint.activate([web.topAnchor.constraint(equalTo:host.topAnchor),web.bottomAnchor.constraint(equalTo:host.bottomAnchor),web.leadingAnchor.constraint(equalTo:host.leadingAnchor),web.trailingAnchor.constraint(equalTo:host.trailingAnchor)])
   web.isHidden = true; views.append(web)
   web.loadHTMLString("<body style='font:18px -apple-system;padding:60px;color:#24364b'><h1>APTpy <small>V1.0.80</small></h1><h2>\(titles[i])</h2><p>Starting your workspace…</p></body>",baseURL:nil)
  }
  home.translatesAutoresizingMaskIntoConstraints = false; host.addSubview(home)
  NSLayoutConstraint.activate([home.topAnchor.constraint(equalTo:host.topAnchor),home.bottomAnchor.constraint(equalTo:host.bottomAnchor),home.leadingAnchor.constraint(equalTo:host.leadingAnchor),home.trailingAnchor.constraint(equalTo:host.trailingAnchor)])
  candidateLoading.alignment = .center; candidateLoading.font = NSFont.systemFont(ofSize:18); candidateLoading.translatesAutoresizingMaskIntoConstraints = false
  host.addSubview(candidateLoading)
  NSLayoutConstraint.activate([candidateLoading.centerXAnchor.constraint(equalTo:host.centerXAnchor),candidateLoading.centerYAnchor.constraint(equalTo:host.centerYAnchor)])
  candidateLoading.isHidden = true
  home.openTool = { [weak self] i in self?.openTool(i) }
  window.makeKeyAndOrderFront(nil); NSApp.activate(ignoringOtherApps:true)
  let p = Process(); p.executableURL = URL(fileURLWithPath:"/opt/anaconda3/bin/python3"); p.arguments = ["-B", Bundle.main.resourceURL!.appendingPathComponent("runtime.py").path]
  let pipe = Pipe(); p.standardOutput = pipe
  pipe.fileHandleForReading.readabilityHandler = { handle in
   let data = handle.availableData
   if data.isEmpty { return }
   DispatchQueue.main.async { self.buffer.append(data); self.consume() }
  }
  process = p
  do { try p.run() } catch { for i in 0..<5 { showError(i,error.localizedDescription) } }
 }
 func consume() {
  while let end = buffer.firstIndex(of:10) {
   let line = buffer.prefix(upTo:end); buffer.removeSubrange(...end)
   guard let obj = try? JSONSerialization.jsonObject(with:line) as? [String:Any],let i = obj["index"] as? Int,views.indices.contains(i) else { continue }
   if let url = obj["url"] as? String, let u = URL(string:url) { urls[i] = u; if order.contains(i) { loadTool(i) } }
   else { showError(i,obj["error"] as? String ?? "Unable to start") }
  }
 }
 func showError(_ i:Int,_ message:String) {
  let safe = message.replacingOccurrences(of:"&",with:"&amp;").replacingOccurrences(of:"<",with:"&lt;")
  views[i].loadHTMLString("<body style='font:18px -apple-system;padding:60px'><h1>\(titles[i])</h1><p>\(safe)</p><p>Logs: ~/Library/Logs/APTpy</p></body>",baseURL:nil)
  if i == 0 { candidateReady = true; if selectedTool == 0 { selectTab(0) } }
 }
 func loadTool(_ i:Int) {
  if !loaded.contains(i), let url = urls[i] { views[i].load(URLRequest(url:url)); loaded.insert(i) }
 }
 func openTool(_ i:Int) {
  if !order.contains(i) { order.append(i); addTab(i) }
  loadTool(i); selectTab(i)
 }
 func addTab(_ i: Int) {
  let item = ToolTab(id: i, title: i == -1 ? "Home" : titles[i])
  item.onSelect = { [weak self] id in self?.selectTab(id) }
  item.onClose = { [weak self] id in self?.closeTab(id) }
  item.onDrag = { [weak self] id, point in self?.moveTab(id, to: point) }
  tabItems[i] = item; tabs.addArrangedSubview(item); item.setSelected(i == selectedTool)
 }
 func closeTab(_ i: Int) {
  guard i != -1, let position = order.firstIndex(of: i), let item = tabItems.removeValue(forKey: i) else { return }
  order.remove(at: position); tabs.removeArrangedSubview(item); item.removeFromSuperview()
  if selectedTool == i { selectTab(order[min(position, order.count - 1)]) }
 }
 func moveTab(_ i: Int, to windowPoint: NSPoint) {
  guard let source = order.firstIndex(of: i) else { return }
  let point = tabs.convert(windowPoint, from: nil)
  guard let target = order.firstIndex(where: { id in id != i && tabItems[id]!.frame.contains(point) }) else { return }
  let other = tabItems[order[target]]!
  if (target > source && point.x < other.frame.midX) || (target < source && point.x > other.frame.midX) { return }
  order.remove(at: source); order.insert(i, at: target)
  let item = tabItems[i]!
  tabs.removeArrangedSubview(item); tabs.insertArrangedSubview(item, at: target)
 }
 func selectTab(_ selected: Int) {
  selectedTool = selected
  for (id, item) in tabItems { item.setSelected(id == selected) }
  home.isHidden = selected != -1
  candidateLoading.isHidden = selected != 0 || candidateReady
  for (i,v) in views.enumerated() {v.isHidden = i != selected || (i == 0 && !candidateReady)}
  if selected == 0 && candidateReady {
   // The web view may have been laid out while hidden. Give Plotly the visible width.
   DispatchQueue.main.asyncAfter(deadline: .now() + 0.1) { [weak self] in
    guard self?.selectedTool == 0 else { return }
    self?.views[0].evaluateJavaScript("window.aptpyResizePlots?.()", completionHandler:nil)
   }
  }
 }
 func userContentController(_ userContentController:WKUserContentController,didReceive message:WKScriptMessage) {
  if message.name == "aptpyChooseFile" {
   guard let kind = message.body as? String, kind == "project" || kind == "epos" else { return }
   let panel = NSOpenPanel()
   panel.canChooseDirectories = false; panel.allowsMultipleSelection = false
   panel.message = kind == "project" ? "Open APTpy project JSON" : "Choose the matching EPOS file"
   panel.beginSheetModal(for: window) { [weak self] result in
    guard let self = self else { return }
    let selected = result == .OK ? panel.url?.path : nil
    let values: [String:Any] = ["kind":kind,"path":selected ?? NSNull()]
    guard let data = try? JSONSerialization.data(withJSONObject:values),
          let json = String(data:data,encoding:.utf8) else { return }
    self.views[3].evaluateJavaScript("window.aptpyFileChosen(\(json))",completionHandler:nil)
   }
   return
  }
  guard message.name == "candidateReady" else { return }
  candidateReady = true
  if selectedTool == 0 { selectTab(0) }
 }
 func applicationShouldTerminateAfterLastWindowClosed(_ sender:NSApplication)->Bool { true }
 func applicationWillTerminate(_ notification:Notification) { process?.terminate() }
 func moduleBackgroundColor(_ index:Int) -> String {
  // Each surface is the launcher color mixed with 80% white, once.
  return ["#ffd8d6", "#ffeacc", "#fff5cc", "#d6f4de", "#ddf5f0"][index]
 }
 func moduleBackgroundScript(_ index:Int) -> String {
  let color = moduleBackgroundColor(index)
  return """
  (() => {
    const color = '\(color)';
    const waitForInterface = \(index == 0 ? "true" : "false");
    const surface = color;
    if (waitForInterface) {
      const observedPlots = new WeakSet();
      let plotSection = null;
      let resizeTimer = null;
      function resizePlots() {
        if (!document.querySelector('.aptpy-section')) return;
        document.querySelectorAll('.aptpy-section .js-plotly-plot').forEach(graph => {
          if (graph.getClientRects().length && window.Plotly?.Plots) {
            window.Plotly.Plots.resize(graph).catch(() => {});
          }
        });
      }
      window.aptpyResizePlots = () => {
        clearTimeout(resizeTimer);
        // Plotly widgets also listen to window resize through their own module.
        resizeTimer = setTimeout(() => window.dispatchEvent(new Event('resize')), 70);
      };
      const sizeObserver = new ResizeObserver(window.aptpyResizePlots);
      const chartObserver = new MutationObserver(() => {
        const section = document.querySelectorAll('.aptpy-section');
        const lastSection = section[section.length - 1];
        if (lastSection && lastSection !== plotSection) {
          plotSection = lastSection;
          sizeObserver.disconnect();
          sizeObserver.observe(plotSection);
        }
        document.querySelectorAll('.aptpy-section .js-plotly-plot').forEach(graph => {
          if (!observedPlots.has(graph)) {
            observedPlots.add(graph);
            window.aptpyResizePlots();
            setTimeout(window.aptpyResizePlots, 350);
          }
        });
      });
      chartObserver.observe(document.documentElement, {childList:true, subtree:true});
      window.addEventListener('resize', resizePlots);
    }
    function tint() {
      const section = waitForInterface ? document.querySelector('.aptpy-section') : null;
      if (waitForInterface && !section) return;
      let style = document.getElementById('aptpy-module-background');
      if (!style) { style = document.createElement('style'); style.id = 'aptpy-module-background'; (document.head || document.documentElement).appendChild(style); }
      style.textContent = `html, body, body > main, body > #app, body > #root, #voila-container, #voila-content, .voila, .jp-Voila, .jp-NotebookPanel, .jp-Notebook, .jp-Notebook-scrollbar, .jp-WindowedPanel-outer, .jp-WindowedPanel-inner { background-color: ${surface} !important; }`;
      if (waitForInterface) style.textContent += `.aptpy-section .widget-output, .aptpy-section .jupyter-widgets-output-area, .aptpy-section .widget-subarea, .aptpy-section .js-plotly-plot { width:100% !important; min-width:0; max-width:100%; box-sizing:border-box; }`;
      document.documentElement.style.setProperty('background-color', surface, 'important');
      if (document.body) document.body.style.setProperty('background-color', surface, 'important');
      if (section) {
        // A solid surface prevents nested translucent layers from darkening the red.
        for (let parent = section.parentElement; parent; parent = parent.parentElement) {
          parent.style.setProperty('background', surface, 'important');
        }
        const header = document.querySelector('.aptpy-titlebar');
        if (header && document.body && !document.getElementById('aptpy-full-header')) {
          const fullHeader = document.createElement('header');
          fullHeader.id = 'aptpy-full-header';
          fullHeader.textContent = 'APTpy — Candidate List Maker';
          fullHeader.style.cssText = 'position:absolute;top:0;left:0;width:100%;height:68px;box-sizing:border-box;background:#fff;color:#18293b;padding:24px 26px 16px;font:700 15px -apple-system,BlinkMacSystemFont,sans-serif;z-index:100;pointer-events:none';
          document.body.style.setProperty('position', 'relative');
          document.body.appendChild(fullHeader);
        }
      }
      if (waitForInterface) window.webkit.messageHandlers.candidateReady.postMessage(true);
    }
    tint();
    if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', tint, { once:true });
    new MutationObserver(() => { if (!document.getElementById('aptpy-module-background') || (waitForInterface && !document.getElementById('aptpy-full-header'))) tint(); }).observe(document.documentElement, { childList:true, subtree:true });
  })();
  """
 }
 func webView(_ webView:WKWebView,runOpenPanelWith parameters:WKOpenPanelParameters,initiatedByFrame frame:WKFrameInfo,completionHandler:@escaping ([URL]?)->Void) {
  let panel = NSOpenPanel();panel.allowsMultipleSelection = parameters.allowsMultipleSelection;panel.canChooseDirectories = parameters.allowsDirectories
  panel.beginSheetModal(for:window) { result in completionHandler(result == .OK ? panel.urls : nil) }
 }
 func webView(_ webView:WKWebView,decidePolicyFor navigationAction:WKNavigationAction,decisionHandler:@escaping (WKNavigationActionPolicy)->Void) {
  decisionHandler(navigationAction.shouldPerformDownload ? .download : .allow)
 }
 func webView(_ webView:WKWebView,decidePolicyFor navigationResponse:WKNavigationResponse,decisionHandler:@escaping (WKNavigationResponsePolicy)->Void) { decisionHandler(navigationResponse.canShowMIMEType ? .allow : .download) }
 func webView(_ webView:WKWebView,navigationAction:WKNavigationAction,didBecome download:WKDownload) { download.delegate = self;downloads.append(download) }
 func webView(_ webView:WKWebView,navigationResponse:WKNavigationResponse,didBecome download:WKDownload) { download.delegate = self;downloads.append(download) }
 func download(_ download:WKDownload,decideDestinationUsing response:URLResponse,suggestedFilename:String,completionHandler:@escaping (URL?)->Void) {
  let panel = NSSavePanel(); panel.nameFieldStringValue = suggestedFilename
  panel.beginSheetModal(for:window) { result in completionHandler(result == .OK ? panel.url : nil) }
 }
 func downloadDidFinish(_ download:WKDownload) { downloads.removeAll { $0 === download } }
}
@main
struct Main {
 static func main() {
  let app = NSApplication.shared
  let delegate = AppDelegate()
  app.delegate = delegate
  app.setActivationPolicy(.regular)
  withExtendedLifetime(delegate) { app.run() }
 }
}
