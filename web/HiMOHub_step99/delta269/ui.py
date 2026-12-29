from pathlib import Path
import subprocess

D = Path(__file__).resolve().parent
S265 = D.parents[1] / "HiMOHub_step265/public"


def source_text():
    return (S265 / "spatial30.js").read_text(), (S265 / "chat66.js").read_text()


def build(out):
    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)
    spatial, chat = source_text()

    def link(src, anchor, before):
        if src.count(anchor) != 1:
            raise ValueError("Unexpected S265 anchor " + anchor)
        return src.replace(anchor, before + anchor)

    spatial = link(
        spatial,
        "\n         }\n       }\n       if(focus260&&valid260()){",
        "\n" + (D / "selection.js").read_text(),
    )
    chat = link(
        chat,
        "   const turns=memory.active().turns\n   const index=previous?",
        """   if(!previous&&chartKey82(window.View71?.snapshot())===chartKey82(current)){
     const floor=document.querySelector('#st-across253[open] [data-changes265]')?.dataset.previous269
     if(['1','5','10','25'].includes(floor)&&floor!==current.floor){
       const {id,a,b,gene,condition}=current
       return {...current,previous265:JSON.stringify({kind:'sections',id,a,b,gene,condition,floor})}
     }
   }
""",
    )
    for name, text in [("spatial30.js", spatial), ("chat66.js", chat)]:
        subprocess.run(["node", "--check"], input=text, text=True, check=True)
        (out / name).write_text(text)
