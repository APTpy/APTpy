import Cocoa

class WorkflowButton: NSButton {
 var color: NSColor = .systemBlue
 var step = 1
 var fillColor: NSColor = .systemBlue
 var hovered = false
 private var hoverArea: NSTrackingArea?
 override func updateTrackingAreas() {
  super.updateTrackingAreas()
  if let old = hoverArea {removeTrackingArea(old)}
  let area = NSTrackingArea(rect:bounds,options:[.mouseEnteredAndExited,.activeAlways,.mouseMoved,.inVisibleRect],owner:self,userInfo:nil)
  addTrackingArea(area); hoverArea = area
 }
 override func mouseEntered(with event:NSEvent) {hovered = true;needsDisplay = true}
 override func mouseExited(with event:NSEvent) {hovered = false;needsDisplay = true}

 override func draw(_ dirtyRect:NSRect) {
  let c = NSPoint(x:125,y:90); let radius:CGFloat = 82
  if hovered {
   fillColor.setFill()
   NSBezierPath(ovalIn:NSRect(x:c.x-70,y:c.y-70,width:140,height:140)).fill()
  }
  let path = NSBezierPath()
  for j in 0...150 {
   let a = CGFloat(-135 + Double(j)*270/150)*CGFloat.pi/180
   let point = NSPoint(x:c.x+radius*cos(a),y:c.y+radius*sin(a))
   if j == 0 { path.move(to:point) } else {path.line(to:point)}
  }
  color.setStroke();path.lineWidth = 3.5;path.stroke()
  let num = "\(step)" as NSString
  num.draw(in:NSRect(x:16,y:58,width:50,height:68),withAttributes:[.font:NSFont.systemFont(ofSize:52,weight:.regular),.strokeColor:color,.strokeWidth:3,.foregroundColor:NSColor.white])
  let style = NSMutableParagraphStyle();style.alignment = .center
  let text = title as NSString
  let attrs:[NSAttributedString.Key:Any] = [.font:NSFont.systemFont(ofSize:16,weight:.bold),.foregroundColor:hovered ? NSColor.white : color,.paragraphStyle:style]
  let rect = text.boundingRect(with:NSSize(width:130,height:90),options:.usesLineFragmentOrigin,attributes:attrs)
  text.draw(in:NSRect(x:60,y:90-rect.height/2,width:130,height:rect.height+2),withAttributes:attrs)
 }
}
class WorkflowHome: NSView {
 override var isFlipped:Bool { true }
 var openTool:((Int)->Void)?
 let colors:[NSColor] = [.systemRed,.systemOrange,.systemYellow,.systemGreen,.systemTeal,.systemBlue,.systemIndigo,.systemPurple]
 let labels = ["Candidate\nList Maker","Range File\nMaker","Add\nBackground","Isotope\nDeconvolution","3D Atomic\nReconstruction","Iso Surface\nReconstruction","1D Profile","Crystallography\nAnalysis"]
 var buttons:[WorkflowButton] = []
 // Each particle keeps its color and advances through all eight connectors.
 // It is hidden while crossing a tool, then emerges on the following line.
 var elapsed:TimeInterval = 0
 var lastTick:TimeInterval = ProcessInfo.processInfo.systemUptime
 let travelDuration:TimeInterval = 1.25
 let toolDelay:TimeInterval = 1.0

 var timer:Timer?
 var logo:NSImage?
 override init(frame:NSRect) {
  super.init(frame:frame)
  wantsLayer = true;layer?.backgroundColor = NSColor.white.cgColor
  logo = NSImage(contentsOf:Bundle.main.resourceURL!.appendingPathComponent("APTpy Logo.png"))
  for i in 0..<8 {
   let b = WorkflowButton(frame:.zero);b.step = i+1;b.fillColor = colors[i];b.color = colors[i].blended(withFraction:0.25,of:.black)!;b.title = labels[i];b.isBordered = false;b.target = self;b.action = #selector(choose(_:));b.tag = i
   b.setAccessibilityLabel(labels[i].replacingOccurrences(of:"\n",with:" "))
   b.toolTip = [0,1,2,3,4].contains(i) ? "Open tool in a tab" : "Planned tool"
   addSubview(b);buttons.append(b)
  }
  timer = Timer.scheduledTimer(withTimeInterval:0.04,repeats:true) { [weak self] _ in guard let s = self else {return}
   let now = ProcessInfo.processInfo.systemUptime
   let delta = now-s.lastTick;s.lastTick = now
   guard !s.isHidden else {return}
   s.elapsed += delta;s.needsDisplay = true }
 }
 required init?(coder:NSCoder) {fatalError()}
 var scale:CGFloat {min(bounds.width/950,bounds.height/850)}
 func center(_ i:Int)->NSPoint {
  let a = CGFloat(i)*CGFloat.pi/4-CGFloat.pi/2
  return NSPoint(x:bounds.midX+300*scale*cos(a),y:bounds.midY+300*scale*sin(a))
 }
 override func layout() {
  super.layout()
  for (i,b) in buttons.enumerated() {
   let c = center(i);b.frame = NSRect(x:c.x-125*scale,y:c.y-90*scale,width:220*scale,height:180*scale)
   b.bounds = NSRect(x:0,y:0,width:220,height:180)
  }
 }
 func connector(_ i:Int)->(NSPoint,NSPoint) {
  let a = center(i),b = center((i+1)%8)
  let dx = b.x-a.x,dy = b.y-a.y,len = hypot(dx,dy),ux = dx/len,uy = dy/len
  return (NSPoint(x:a.x+75*scale*ux,y:a.y+75*scale*uy),NSPoint(x:b.x-75*scale*ux,y:b.y-75*scale*uy))
 }
 override func draw(_ rect:NSRect) {
  NSColor.white.setFill();bounds.fill()
  for i in 0..<8 {
   let (p,q) = connector(i)
   let line = NSBezierPath();line.move(to:p);line.line(to:q);line.lineWidth = 6*scale;colors[i].withAlphaComponent(0.4).setStroke();line.stroke()
  }
  let segmentDuration = travelDuration+toolDelay
  let progress = elapsed/segmentDuration
  for particle in 0..<8 {
   let position = progress+Double(particle)*1.11
   let segment = Int(position.rounded(.down))%8
   let segmentTime = (position-position.rounded(.down))*segmentDuration
   guard segmentTime < travelDuration else {continue}
   let t = CGFloat(segmentTime/travelDuration)
   let (p,q) = connector(segment)
   colors[particle].setFill()
   NSBezierPath(ovalIn:NSRect(x:p.x+(q.x-p.x)*t-9*scale,y:p.y+(q.y-p.y)*t-9*scale,width:18*scale,height:18*scale)).fill()
  }
  let box = NSRect(x:bounds.midX-100*scale,y:bounds.midY-100*scale,width:200*scale,height:200*scale)
  NSGraphicsContext.saveGraphicsState();NSBezierPath(ovalIn:box).addClip();logo?.draw(in:box,from:.zero,operation:.sourceOver,fraction:1,respectFlipped:true,hints:nil);NSGraphicsContext.restoreGraphicsState()
  NSColor.systemBlue.setStroke();let rim = NSBezierPath(ovalIn:box);rim.lineWidth = 4*scale;rim.stroke()
 }
 @objc func choose(_ button:NSButton) {
  if let index = [0:0,1:1,2:2,3:3,4:4][button.tag] {openTool?(index)}
  else { let alert = NSAlert();alert.messageText = labels[button.tag].replacingOccurrences(of:"\n",with:" ");alert.informativeText = "This tool is planned for a future version of APTpy.";alert.beginSheetModal(for:window!) }
 }
}
