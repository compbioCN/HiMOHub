"""Wire the release program IDs before constructing database evidence."""


def connect(agent, release, immune):
    immune.install(agent, byprogram=release.byprogram)
    release.aliases = immune.ALIASES
    run = agent.run

    def query(*args, **kwargs):
        packet = run(*args, **kwargs)
        packet["version"] = "HiMOAgent 69"
        return packet

    agent.run = query
